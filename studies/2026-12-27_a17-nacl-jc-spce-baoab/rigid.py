"""Temperatures of a run with rigid molecules (README §4, Step 0; planned, not approved).

    HDF5_USE_FILE_LOCKING=FALSE ../../ucmd-analysis/.venv/bin/python -I rigid.py DT_FS SKIP_PS TRAJ.h5 > json

Per frame, from stored positions, velocities and forces (H5MD, nm, ps, amu, kJ/mol):
- T_on  = Σ m (v − V_sys)² / (N_dof k), N_dof = 3N − N_c − 3: the displayed (on-step) temperature;
- T_com = Σ_I M_I (V_I − V_sys)² / ((3 N_mol − 3) k): the molecule centres (ADR 0020 item 2);
- ΔT_half = Δt² Σ |f_⊥|²_{M⁻¹} / (4 N_dof k), with f_⊥ the force projected onto the constraints.
  For a rigid molecule Σ_i |f_⊥,i|²/m_i = |F|²/M + τ·I⁻¹τ (total force F, torque τ about the centre
  of mass, inertia tensor I). This is ADR 0020's ΔT_half with the constraints (mine, to leading
  order in Δt; the curvature and centripetal terms are left out, README §4.2);
- ΔT_half_raw = the same with the unprojected forces, what `dthalf.py` of the Gruber chain gives
  (it assumes no constraints) once its N_dof counts them;
- ½T_c = Δt² Σ |F_c|²/m / (8 N_dof k), F_c the exact constraint force m a − f of each rigid
  molecule (a from the rigid-body equations, with ω from the velocities). It is the prediction of
  the hypothesis in README §4.3 for how far a Nosé–Hoover chain that reads the kinetic energy before
  RATTLE holds the on-step temperature below its target (mine).

Rigid molecules with at least three atoms and single atoms only; anything else is refused.
Numpy and h5py (the ucmd-analysis venv).
"""

from __future__ import annotations

import json
import sys
from dataclasses import dataclass

import numpy as np

K_B = 1.380649e-23 * 6.02214076e23 / 1000.0  # kJ mol⁻¹ K⁻¹, CODATA 2018 (exact SI values)
N_BLOCKS = 10


def unwrap(x: np.ndarray, box_diag: np.ndarray) -> np.ndarray:
    """Molecules (n_mol, k, 3) whole around their first atom, minimum image in an orthorhombic box."""
    return x - box_diag * np.round((x - x[:, :1]) / box_diag)


def _centre(x: np.ndarray, m: np.ndarray) -> np.ndarray:
    return np.einsum("k,nkd->nd", m, x) / m.sum()


def _inertia(r: np.ndarray, m: np.ndarray) -> np.ndarray:
    """Inertia tensors (n, 3, 3) of bodies with atom offsets r (n, k, 3) from their centres (amu nm²)."""
    rr = np.einsum("k,nkd,nkd->n", m, r, r)
    outer = np.einsum("k,nka,nkb->nab", m, r, r)
    return rr[:, None, None] * np.eye(3) - outer


def angular_velocities(x: np.ndarray, v: np.ndarray, m: np.ndarray) -> np.ndarray:
    """ω = I⁻¹ L of each body (rad/ps)."""
    r = x - _centre(x, m)[:, None]
    u = v - _centre(v, m)[:, None]
    ang = np.einsum("k,nkd->nd", m, np.cross(r, u))
    return np.linalg.solve(_inertia(r, m), ang[..., None])[..., 0]


def constraint_forces(x: np.ndarray, v: np.ndarray, f: np.ndarray, m: np.ndarray) -> np.ndarray:
    """Exact constraint forces F_c = m a − f (kJ/mol/nm) of rigid bodies (n, k, 3).

    a = F/M + α × r + ω × (ω × r), with I α = τ − ω × (I ω) (Euler's equations in the lab frame)."""
    r = x - _centre(x, m)[:, None]
    inertia = _inertia(r, m)
    w = angular_velocities(x, v, m)
    big_f = f.sum(axis=1)
    tau = np.cross(r, f).sum(axis=1)
    ang = np.einsum("nab,nb->na", inertia, w)
    alpha = np.linalg.solve(inertia, (tau - np.cross(w, ang))[..., None])[..., 0]
    a = (big_f / m.sum())[:, None] + np.cross(alpha[:, None], r)
    a = a + np.cross(w[:, None], np.cross(w[:, None], r))
    return m[None, :, None] * a - f


def body_terms(x: np.ndarray, v: np.ndarray, f: np.ndarray, m: np.ndarray) -> np.ndarray:
    """Per body: Σ|f_⊥|²/m = |F|²/M + τ·I⁻¹τ, and Σ|F_c|²/m (both kJ/mol/ps²), stacked (2, n)."""
    r = x - _centre(x, m)[:, None]
    big_f = f.sum(axis=1)
    tau = np.cross(r, f).sum(axis=1)
    rot = np.linalg.solve(_inertia(r, m), tau[..., None])[..., 0]
    proj = np.einsum("nd,nd->n", big_f, big_f) / m.sum() + np.einsum("nd,nd->n", tau, rot)
    fc = constraint_forces(x, v, f, m)
    return np.stack([proj, np.einsum("nkd,k->n", fc**2, 1.0 / m)])


@dataclass(frozen=True)
class Layout:
    """Atoms of a system package in canonical order: single atoms and rigid molecules."""

    masses: np.ndarray
    singles: np.ndarray
    bodies: list[np.ndarray]  # per rigid molecule type: (n_molecules, atoms) global indices
    n_constraints: int

    @property
    def n_atoms(self) -> int:
        return len(self.masses)

    @property
    def n_dof(self) -> int:
        """Of the displayed temperature: centre-of-mass motion removed (the engine and the bridge)."""
        return 3 * self.n_atoms - self.n_constraints - 3

    @property
    def n_molecules(self) -> int:
        return len(self.singles) + sum(len(b) for b in self.bodies)

    @classmethod
    def from_system(cls, doc: dict) -> Layout:
        masses, singles, bodies, n_c, offset = [], [], {}, 0, 0
        for comp in doc["components"]:
            name = comp["molecule_type"]
            mt = doc["molecule_types"][name]
            k = len(mt["atoms"])
            cons = mt.get("constraints", [])
            if k > 1 and not (k >= 3 and len(cons) == 3 * k - 6):
                raise ValueError(
                    f"molecule type {name!r} is not rigid ({len(cons)} constraints for {k} atoms); "
                    "rigid.py handles rigid molecules of three or more atoms and single atoms only"
                )
            for _ in range(comp["count"]):
                masses += [a["mass_amu"] for a in mt["atoms"]]
                if k == 1:
                    singles.append(offset)
                else:
                    bodies.setdefault(name, []).append(list(range(offset, offset + k)))
                    n_c += len(cons)
                offset += k
        return cls(np.array(masses, dtype=float), np.array(singles, dtype=int),
                   [np.array(b, dtype=int) for b in bodies.values()], n_c)  # fmt: skip


def frame_stats(x, v, f, box_diag, layout: Layout, dt_ps: float) -> dict:
    """The per-frame quantities of the module docstring (temperatures in K)."""
    x, v, f = (np.asarray(a, dtype=float) for a in (x, v, f))
    m = layout.masses
    v_sys = (m[:, None] * v).sum(0) / m.sum()
    t_on = float(np.sum(m[:, None] * (v - v_sys) ** 2)) / (layout.n_dof * K_B)
    com_ke = float(np.sum(m[layout.singles, None] * (v[layout.singles] - v_sys) ** 2))
    proj = float(np.sum(f[layout.singles] ** 2 / m[layout.singles, None]))
    cnorm = 0.0
    for idx in layout.bodies:
        mb = m[idx[0]]
        xb = unwrap(x[idx], np.asarray(box_diag, dtype=float))
        vcom = _centre(v[idx], mb)
        com_ke += float(mb.sum() * np.sum((vcom - v_sys) ** 2))
        p, c = body_terms(xb, v[idx], f[idx], mb)
        proj += float(p.sum())
        cnorm += float(c.sum())
    scale = dt_ps * dt_ps / (layout.n_dof * K_B)
    return {
        "T_on_K": t_on,
        "T_com_K": com_ke / ((3 * layout.n_molecules - 3) * K_B),
        "dT_half_K": scale * proj / 4.0,
        "dT_half_raw_K": scale * float(np.sum(f**2 / m[:, None])) / 4.0,
        "half_T_c_K": scale * cnorm / 8.0,
    }


def block_se(values, n_blocks: int = N_BLOCKS) -> float:
    """Standard error of the mean from consecutive, equally long blocks."""
    v = np.asarray(values, dtype=float)
    size = len(v) // n_blocks
    if size < 1 or n_blocks < 2:
        raise ValueError(f"{len(v)} values do not fill {n_blocks} blocks")
    means = v[: size * n_blocks].reshape(n_blocks, size).mean(axis=1)
    return float(means.std(ddof=1) / np.sqrt(n_blocks))


def within(difference: float, se: float) -> bool:
    """ADR 0020 item 2: within 2 SE or 0.5 K."""
    return abs(difference) <= max(0.5, 2.0 * se)


def _open(path: str, groups: tuple[str, ...]):
    """The layout, the H5MD particle group and the frame steps, times and boxes; `groups` must be stored at the
    steps of the positions."""
    import h5py

    fh = h5py.File(path, "r")
    doc = json.loads(fh["parameters/ucmd/system_json"][()])
    layout = Layout.from_system(doc)
    g = fh["particles/all"]
    if not np.allclose(g["mass"][()], layout.masses):
        raise ValueError(f"{path}: masses differ from the embedded system.json")
    steps = g["position/step"][()]
    for group in groups:
        if group not in g:
            raise ValueError(f"{path}: no {group} group; run with [output.trajectory] {group}s = true")
        if not np.array_equal(g[f"{group}/step"][()], steps):
            raise ValueError(f"{path}: {group} and positions are not stored at the same steps")
    counts = {c["molecule_type"]: c["count"] for c in doc["components"]}
    return fh, g, layout, steps, g["position/time"][()], counts


def _box_diag(g, box_steps: np.ndarray, step: int) -> np.ndarray:
    j = min(int(np.searchsorted(box_steps, step)), len(box_steps) - 1)
    box = np.asarray(g["box/edges/value"][j], dtype=float)
    return np.diag(box) if box.ndim == 2 else box


def trajectory_stats(path: str, dt_ps: float, skip_ps: float) -> dict:
    """Per-frame arrays of `frame_stats` for the frames at or after `skip_ps` (Step 0: velocities and forces)."""
    fh, g, layout, steps, times, _ = _open(path, ("velocity", "force"))
    with fh:
        box_steps = g["box/edges/step"][()]
        rows: dict[str, list[float]] = {}
        for i in np.flatnonzero(times >= skip_ps):
            s = frame_stats(g["position/value"][i], g["velocity/value"][i], g["force/value"][i],
                            _box_diag(g, box_steps, steps[i]), layout, dt_ps)  # fmt: skip
            for key, val in s.items():
                rows.setdefault(key, []).append(val)
    out: dict = {key: np.array(val) for key, val in rows.items()}
    out["time_ps"] = times[times >= skip_ps]
    out["n_dof"] = layout.n_dof
    return out


def velocity_temperatures(path: str, skip_ps: float) -> dict:
    """T_on and T_com per frame from stored velocities only (the production runs' ADR 0020 check)."""
    fh, g, layout, _, times, counts = _open(path, ("velocity",))
    m = layout.masses
    with fh:
        t_on, t_com = [], []
        for i in np.flatnonzero(times >= skip_ps):
            v = np.asarray(g["velocity/value"][i], dtype=float)
            v_sys = (m[:, None] * v).sum(0) / m.sum()
            t_on.append(float(np.sum(m[:, None] * (v - v_sys) ** 2)) / (layout.n_dof * K_B))
            ke = float(np.sum(m[layout.singles, None] * (v[layout.singles] - v_sys) ** 2))
            for idx in layout.bodies:
                mb = m[idx[0]]
                ke += float(mb.sum() * np.sum((_centre(v[idx], mb) - v_sys) ** 2))
            t_com.append(ke / ((3 * layout.n_molecules - 3) * K_B))
    return {"T_on_K": np.array(t_on), "T_com_K": np.array(t_com), "time_ps": times[times >= skip_ps],
            "counts": counts}  # fmt: skip


def summary(stats: dict, n_blocks: int = N_BLOCKS) -> dict:
    keys = ("T_on_K", "T_com_K", "dT_half_K", "dT_half_raw_K", "half_T_c_K")
    out = {"frames": len(stats["time_ps"]), "n_dof": stats["n_dof"]}
    for k in keys:
        out[k] = {"mean": float(np.mean(stats[k])), "se": block_se(stats[k], n_blocks)}
    return out


def main(argv: list[str]) -> int:
    if len(argv) != 3:
        print(__doc__, file=sys.stderr)
        return 2
    dt_fs, skip_ps, path = float(argv[0]), float(argv[1]), argv[2]
    print(json.dumps(summary(trajectory_stats(path, dt_fs * 1e-3, skip_ps)), indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
