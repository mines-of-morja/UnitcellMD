"""Shared small code of the velocity check (own code; nothing from ucmd-analysis).

Units as in the files: nm, ps, g/mol, K. K_B in kJ/(mol K) from the exact SI values.
"""

import json
import tomllib

import numpy as np

KB = 1.380649e-23 * 6.02214076e23 * 1e-3  # kJ/(mol K) = (g/mol) (nm/ps)^2 / K
BAR = 1e25 / 6.02214076e23  # 1 kJ/(mol nm^3) in bar: 1e3 J / N_A / 1e-27 m^3 / 1e5

# IUPAC standard atomic masses (abridged/conventional values 2021; F, Na, P are mononuclidic).
# Typed here on purpose: the masses of the files are what is being checked.
IUPAC = {"H": 1.008, "Li": 6.94, "C": 12.011, "O": 15.999, "F": 18.998403162,
         "Na": 22.98976928, "P": 30.973761998, "Cl": 35.45}  # fmt: skip
FORMULA = {
    "Li": {"Li": 1}, "PF6": {"P": 1, "F": 6}, "EC": {"C": 3, "H": 4, "O": 3},
    "DMC": {"C": 3, "H": 6, "O": 3}, "EMC": {"C": 4, "H": 8, "O": 3}, "VC": {"C": 3, "H": 2, "O": 3},
    "HOH": {"H": 2, "O": 1}, "Na": {"Na": 1}, "Cl": {"Cl": 1},
}  # fmt: skip


class System:
    """Elements, molecules and IUPAC masses of one trajectory; atoms of a molecule are contiguous."""

    def __init__(self, h5):
        g = h5["particles/all"]
        self.file_mass = g["mass"][:]
        mol = g["molecule_index"][:]
        names, syms = np.array(list(IUPAC)), np.array(list(IUPAC.values()))
        self.el = names[np.argmin(np.abs(self.file_mass[:, None] - syms[None]), axis=1)]
        self.m = np.array([IUPAC[e] for e in self.el])
        self.start = np.flatnonzero(np.r_[True, np.diff(mol) != 0])
        assert len(self.start) == mol.max() + 1, "molecules are not contiguous"
        self.nat = np.diff(np.r_[self.start, len(mol)])
        self.mol = np.repeat(np.arange(len(self.start)), self.nat)
        known = {tuple(sorted(f.items())): n for n, f in FORMULA.items()}
        self.name = np.array(
            [known[tuple(sorted(_count(self.el[s : s + n]).items()))]
             for s, n in zip(self.start, self.nat, strict=True)])  # fmt: skip
        self.M = np.array([sum(IUPAC[e] * k for e, k in FORMULA[n].items()) for n in self.name])
        self.species = [n for n in FORMULA if (self.name == n).any()]
        self.f_com = (
            1.0 - self.M / self.M.sum()
        )  # <M V^2> = 3 kT (1 - M/M_tot): total momentum is 0

    def sum(self, a):
        """Sum over the atoms of each molecule; a is (frames, atoms, ...)."""
        return np.add.reduceat(a, self.start, axis=1)

    def com(self, a):
        return self.sum(a * self.m[None, :, None]) / self.M[None, :, None]


def _count(els):
    return {str(e): int((els == e).sum()) for e in set(els)}


def split(s, x, v):
    """m v^2 split per molecule and frame: centre (M V^2), rotation (L I^-1 L), rest; and per atom.

    For velocities drawn from exp(-K/kT) at fixed positions L is Gaussian with covariance kT*I, so
    <L I^-1 L> = 3 kT holds for a flexible molecule too, configuration by configuration.
    With v replaced by F/m the same function splits sum F^2/m (used by expect.py).
    """
    m = s.m[None, :, None]
    V, X = s.com(v), s.com(x)
    u, d = v - V[:, s.mol], x - X[:, s.mol]
    ang = s.sum(m * np.cross(d, u))
    r2 = s.sum(s.m[None, :] * (d**2).sum(-1))
    inertia = r2[..., None, None] * np.eye(3) - s.sum(
        m[..., None] * d[..., :, None] * d[..., None, :]
    )
    poly = s.nat > 2
    rot = np.zeros(r2.shape)
    rot[:, poly] = np.einsum(
        "fma,fma->fm", ang[:, poly], np.linalg.solve(inertia[:, poly], ang[:, poly][..., None])[..., 0])  # fmt: skip
    cen = s.M[None] * (V**2).sum(-1)
    tot = s.sum(s.m[None] * (v**2).sum(-1))
    return V, X, cen, rot, tot - cen - rot


def config(h5):
    if "parameters/ucmd/run_config_toml" not in h5:  # plain-OpenMM cross-check: no run.toml
        return {
            "run": {"integrator": "openmm NoseHooverIntegrator", "timestep_fs": 1.0, "steps": None}
        }
    return tomllib.loads(_text(h5["parameters/ucmd/run_config_toml"][()]))


def _text(b):
    return b.decode() if isinstance(b, bytes) else str(b)


def dump(path, obj):
    with open(path, "w") as fh:
        json.dump(obj, fh, indent=1)
        fh.write("\n")
