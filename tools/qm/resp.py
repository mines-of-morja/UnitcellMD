"""RESP partial charges from the QM electrostatic potential, per molecule (layer 0, roadmap R3).

Ab-initio replacement for the LigParGen 1.14*CM1A-LBCC charges (ADR 0024 draft, R3). Runs
inside the Psi4 image (tools/qm/Dockerfile), validation only, like `polarizability.py` and
`li_binding_qm.py`: no component imports it.

    docker run --rm -u "$(id -u):$(id -g)" -e HOME=/tmp -e USER=psi4 -v "$PWD:/work" -w /work \
        ucmd-psi4:1.9.1 python resp.py --molecule EC --xyz EC.xyz \
        --toml EC.toml --method wb97x-d --basis aug-cc-pvdz --charge 0 --out EC_resp.json

Per molecule:
1. the geometry is optimized at METHOD/BASIS (scf_type df, no_reorient no_com, so the QM frame
   stays the input frame);
2. the Merz–Kollman/Singh–Kollman layered vdW surface is built (default scales 1.4, 1.6, 1.8,
   2.0 times the Bondi vdW radii, density 1.0 point/Å², Fibonacci spirals; Singh & Kollman,
   J. Comput. Chem. 5, 437 (1984) [to be ledgered]; Bondi radii: A. Bondi, J. Phys. Chem. 68,
   441 (1964) [to be ledgered]);
3. one SCF plus one oeprop GRID_ESP evaluation gives the ESP at the surface points [to be
   checked against the Psi4 1.9.1 manual: the oeprop call signature, the "GRID_ESP" property
   name, the grid.dat file name and its units (bohr), and where the result lands
   (grid_esp.dat or a wfn variable)];
4. the charges are fitted to the ESP with the two-stage RESP recipe: hyperbolic restraint
   chi2_rstr = a * sum(sqrt(q^2 + b^2) - b) on the non-H atoms, a = 0.0005 with all atoms free,
   then a = 0.001 with only the methyl/methylene carbons and their hydrogens refitted
   (b = 0.1 both stages; Bayly et al., J. Phys. Chem. 97, 10269 (1993) [to be ledgered]). The
   restraint is solved by the standard iterative reweighting (the secant weight
   a/sqrt(q^2+b^2) iterated to self-consistency).

Cost per molecule and conformer: one geometry optimization, one SCF and one ESP evaluation.

The QM level is an open question (ADR 0024, decision c): classic RESP is HF/6-31G*, the
default here is the polarizability.py level (wb97x-d/aug-cc-pvdz). Expose, don't decide.
RESP2-style gas/PCM averaging (Schauperl et al., J. Chem. Theory Comput. 16, 5012 (2020)
[to be ledgered]) is documented but NOT implemented: --pcm-epsilon is a reserved placeholder
that errors out; only the gas-phase path exists.

Psi4 is only importable inside the image, so every psi4 import sits inside the driver
functions; the pure functions (surface points, design matrix, fit, equivalences, dipole,
RRMS, TOML reading) are unit-tested on the host without Psi4.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import time
import tomllib
from pathlib import Path

import numpy as np

# CODATA 2018 (spec/units.md): bohr radius 5.29177210903e-11 m
ANGSTROM_PER_BOHR = 0.529177210903
BOHR_PER_ANGSTROM = 1.0 / ANGSTROM_PER_BOHR
# dipole: e * a0 = 1.602176634e-19 C * 5.29177210903e-11 m = 8.4783536255e-30 C m;
# 1 D = 3.33564e-30 C m
DEBYE_PER_E_BOHR = 8.4783536255e-30 / 3.33564e-30

# Bondi vdW radii, Å (A. Bondi, J. Phys. Chem. 68, 441 (1964) [to be ledgered]), the radii of
# the Merz–Kollman/Singh–Kollman surface construction. Covers the project's elements.
VDW_RADII_ANG = {"H": 1.20, "C": 1.70, "N": 1.55, "O": 1.52, "F": 1.47, "P": 1.80, "Li": 1.82}
VDW_RADII_SOURCE = "Bondi, J. Phys. Chem. 68, 441 (1964) [to be ledgered]"

# covalent radii, Å (Cordero et al., Dalton Trans. 2008, 2832), for the connectivity fallback
# when no builder TOML is given (same table as cluster_dft.py)
R_COV = {"H": 0.31, "C": 0.76, "O": 0.66, "F": 0.57, "P": 1.07, "Li": 1.28}

# Merz–Kollman/Singh–Kollman surface defaults [to be ledgered: Singh & Kollman 1984]
DEFAULT_SCALES = (1.4, 1.6, 1.8, 2.0)
DEFAULT_DENSITY_PER_ANG2 = 1.0

# RESP two-stage hyperbolic restraint (Bayly et al., J. Phys. Chem. 97, 10269 (1993)
# [to be ledgered]): chi2_rstr = a * sum_nonH(sqrt(q^2 + b^2) - b)
RESP_STAGE1_A = 0.0005
RESP_STAGE2_A = 0.001
RESP_B = 0.1

# Psi4 oeprop file names [to be checked against the Psi4 1.9.1 manual]
GRID_FILE = "grid.dat"
GRID_ESP_FILE = "grid_esp.dat"

FORMAT = "ucmd-resp-charges"
FORMAT_VERSION = 1

Atom = tuple[str, float, float, float]


def read_xyz(path: Path) -> list[Atom]:
    lines = Path(path).read_text(encoding="utf-8").splitlines()
    n = int(lines[0])
    rows = map(str.split, lines[2 : 2 + n])
    return [(r[0].capitalize(), float(r[1]), float(r[2]), float(r[3])) for r in rows]


def read_builder_toml(path: Path) -> dict:
    """Atom names, elements (topology order), bonds (0-based) and formal charge of a builder
    molecule TOML (ucmd-builder forcefields/*.toml). The builder is not modified; this only
    reads its format."""
    data = tomllib.loads(Path(path).read_text(encoding="utf-8"))
    atoms = data["atoms"]
    return {
        "names": [str(a["name"]) for a in atoms],
        "elements": [str(a["element"]).capitalize() for a in atoms],
        "bonds": [(int(b["atoms"][0]), int(b["atoms"][1])) for b in data.get("bonds", [])],
        "formal_charge": int(data.get("formal_charge", 0)),
    }


def covalent_bonds(xyz_ang, elements) -> list[tuple[int, int]]:
    """Connectivity fallback from covalent radii (1.2 × (r_i + r_j)), as cluster_dft.py."""
    xyz = np.asarray(xyz_ang, dtype=float)
    out = []
    for i in range(len(xyz)):
        for j in range(i + 1, len(xyz)):
            cut = 1.2 * (R_COV[elements[i]] + R_COV[elements[j]])
            if float(np.linalg.norm(xyz[i] - xyz[j])) < cut:
                out.append((i, j))
    return out


def fibonacci_sphere(n: int) -> np.ndarray:
    """n approximately equal-area points on the unit sphere (golden-angle spiral)."""
    if n < 1:
        raise ValueError(f"n must be >= 1, got {n}")
    i = np.arange(n, dtype=float) + 0.5
    z = 1.0 - 2.0 * i / n
    r = np.sqrt(np.maximum(0.0, 1.0 - z**2))
    phi = i * math.pi * (3.0 - math.sqrt(5.0))
    return np.column_stack([r * np.cos(phi), r * np.sin(phi), z])


def surface_points(
    xyz_ang,
    elements,
    scales: tuple[float, ...] = DEFAULT_SCALES,
    density_per_ang2: float = DEFAULT_DENSITY_PER_ANG2,
) -> np.ndarray:
    """Merz–Kollman/Singh–Kollman layered vdW surface points, (M, 3) in Å.

    For each atom and each scale s, a Fibonacci spiral of round(4 pi (s r)^2 density) points
    is placed on the sphere of radius s * r_vdw, and every point inside another atom's sphere
    of the same layer (same s) is dropped. Radii: VDW_RADII_ANG (Bondi 1964
    [to be ledgered]).
    """
    xyz = np.asarray(xyz_ang, dtype=float)
    if xyz.ndim != 2 or xyz.shape[1] != 3:
        raise ValueError(f"expected an (N, 3) geometry, got shape {xyz.shape}")
    elements = [str(e).capitalize() for e in elements]
    if len(elements) != len(xyz):
        raise ValueError(f"{len(elements)} elements for {len(xyz)} atoms")
    try:
        radii = np.array([VDW_RADII_ANG[e] for e in elements])
    except KeyError as exc:
        raise ValueError(f"no vdW radius for element {exc.args[0]}") from None
    scales = tuple(float(s) for s in scales)
    if not scales or min(scales) <= 0:
        raise ValueError(f"scales must be positive, got {scales}")
    if density_per_ang2 <= 0:
        raise ValueError(f"density_per_ang2 must be positive, got {density_per_ang2}")
    shells = []
    for i in range(len(xyz)):
        for s in scales:
            r = s * radii[i]
            n_pts = max(1, round(4.0 * math.pi * r * r * density_per_ang2))
            shell = xyz[i] + r * fibonacci_sphere(n_pts)
            if len(xyz) > 1:
                d = np.linalg.norm(shell[:, None, :] - xyz[None, :, :], axis=2)
                keep = np.all(d >= (s * radii)[None, :] * (1.0 - 1e-9), axis=1)
                shell = shell[keep]
            shells.append(shell)
    return np.vstack(shells)


def esp_design_matrix(points, xyz) -> np.ndarray:
    """ESP design matrix A[i, j] = 1 / |points_i - xyz_j|, points and xyz in bohr, so A is in
    bohr^-1 and A @ q (q in e) is the ESP in hartree/e (atomic units)."""
    p = np.asarray(points, dtype=float)
    x = np.asarray(xyz, dtype=float)
    if p.ndim != 2 or p.shape[1] != 3:
        raise ValueError(f"points must be (M, 3), got {p.shape}")
    if x.ndim != 2 or x.shape[1] != 3:
        raise ValueError(f"xyz must be (N, 3), got {x.shape}")
    d = np.linalg.norm(p[:, None, :] - x[None, :, :], axis=2)
    if float(d.min()) < 1e-8:
        raise ValueError("a surface point sits on an atom")
    return 1.0 / d


def fit_charges(
    A,
    V,
    total_charge: float,
    equivalences=(),
    restraint: dict | None = None,
    free=None,
    q0=None,
) -> np.ndarray:
    """Least-squares ESP fit min ||A q - V||^2 s.t. sum(q) = total_charge (Lagrange
    multiplier), with equal-charge constraints for the equivalence groups and the RESP
    hyperbolic restraint.

    equivalences: groups of atom indices constrained to the same charge. restraint: None, or
    {"a": ..., "b": ..., "atoms": [...]} for chi2_rstr = a * sum_atoms(sqrt(q^2 + b^2) - b),
    solved by iterative reweighting (secant weight a/sqrt(q^2+b^2); classically atoms are the
    non-H atoms, Bayly 1993 [to be ledgered]). free: boolean mask; frozen atoms keep their q0
    values and only contribute to V and the total charge (stage 2 of RESP).
    """
    A = np.asarray(A, dtype=float)
    V = np.asarray(V, dtype=float)
    if A.ndim != 2:
        raise ValueError(f"A must be 2-d, got shape {A.shape}")
    n = A.shape[1]
    if V.shape != (A.shape[0],):
        raise ValueError(f"V must be ({A.shape[0]},), got {V.shape}")
    free = np.ones(n, dtype=bool) if free is None else np.asarray(free, dtype=bool)
    q0 = np.zeros(n) if q0 is None else np.asarray(q0, dtype=float)
    if free.shape != (n,) or q0.shape != (n,):
        raise ValueError(f"free and q0 must be ({n},), got {free.shape} and {q0.shape}")
    v_eff = V - A[:, ~free] @ q0[~free]
    t_eff = float(total_charge) - float(q0[~free].sum())
    # one variable per equivalence group of free atoms; lone free atoms are their own group
    assigned: dict[int, int] = {}
    groups: list[list[int]] = []
    for g in equivalences:
        g = [int(i) for i in g]
        in_g = [i for i in g if free[i]]
        if in_g and len(in_g) != len(g):
            raise ValueError("an equivalence group must be entirely free or entirely frozen")
        for i in in_g:
            if i in assigned:
                raise ValueError(f"atom {i} is in two equivalence groups")
            assigned[i] = len(groups)
        if in_g:
            groups.append(in_g)
    for i in range(n):
        if free[i] and i not in assigned:
            groups.append([i])
    k = len(groups)
    A_r = np.zeros((A.shape[0], k))
    for j, g in enumerate(groups):
        A_r[:, j] = A[:, g].sum(axis=1)
    sizes = np.array([len(g) for g in groups], dtype=float)
    gram = A_r.T @ A_r
    rhs = A_r.T @ v_eff
    if restraint is None:
        a_r, b_r, weights = 0.0, 1.0, np.zeros(k)
    else:
        a_r = float(restraint["a"])
        b_r = float(restraint["b"])
        r_atoms = {int(i) for i in restraint.get("atoms", range(n))}
        weights = np.array([sum(1 for i in g if i in r_atoms) for g in groups], dtype=float)

    def solve(diag: np.ndarray) -> np.ndarray:
        m = np.zeros((k + 1, k + 1))
        m[:k, :k] = 2.0 * gram + np.diag(diag)
        m[:k, k] = sizes
        m[k, :k] = sizes
        r = np.concatenate([2.0 * rhs, [t_eff]])
        return np.linalg.solve(m, r)[:k]

    if restraint is None:
        x = solve(np.zeros(k))
    else:
        x = np.zeros(k)
        for _ in range(100):
            x_new = solve(a_r * weights / np.sqrt(x**2 + b_r**2))
            if float(np.max(np.abs(x_new - x))) < 1e-10:
                x = x_new
                break
            x = x_new
    q = q0.copy()
    for j, g in enumerate(groups):
        for i in g:
            q[i] = x[j]
    return q


def methyl_methylene_mask(elements, bonds) -> np.ndarray:
    """Stage-2 free mask of the Bayly 1993 RESP recipe [to be ledgered]: the carbons bearing
    two or more hydrogens (CH2/CH3) and those hydrogens; everything else stays frozen."""
    elements = [str(e).capitalize() for e in elements]
    adj: list[list[int]] = [[] for _ in elements]
    for i, j in bonds:
        adj[int(i)].append(int(j))
        adj[int(j)].append(int(i))
    mask = np.zeros(len(elements), dtype=bool)
    for i, el in enumerate(elements):
        if el == "C":
            hs = [j for j in adj[i] if elements[j] == "H"]
            if len(hs) >= 2:
                mask[i] = True
                mask[hs] = True
    return mask


def resp_two_stage(A, V, elements, bonds, total_charge: float, equivalences=()):
    """The two-stage RESP fit (Bayly 1993 [to be ledgered]): stage 1 restrains all non-H
    atoms with a = 0.0005; stage 2 refits only the CH2/CH3 groups with a = 0.001, the rest
    frozen. Returns (charges, info)."""
    elements = [str(e).capitalize() for e in elements]
    heavy = [i for i, el in enumerate(elements) if el != "H"]
    q1 = fit_charges(
        A, V, total_charge, equivalences,
        restraint={"a": RESP_STAGE1_A, "b": RESP_B, "atoms": heavy},
    )
    free = methyl_methylene_mask(elements, bonds)
    q2 = fit_charges(
        A, V, total_charge, equivalences,
        restraint={"a": RESP_STAGE2_A, "b": RESP_B, "atoms": heavy},
        free=free, q0=q1,
    )
    return q2, {"q_stage1": q1, "stage2_free": free}


def equivalence_groups(elements, bonds) -> list[tuple[int, ...]]:
    """Topologically equivalent atoms: same element and same iterated neighbourhood.

    Morgan-like refinement: the colour starts as the element and is refined by the sorted
    colours of the bonded neighbours until the partition is stable. bonds are 0-based (i, j)
    pairs. Returns the groups as sorted tuples, ordered by their first atom.
    """
    elements = [str(e).capitalize() for e in elements]
    n = len(elements)
    adj: list[list[int]] = [[] for _ in elements]
    for i, j in bonds:
        i, j = int(i), int(j)
        adj[i].append(j)
        adj[j].append(i)
    color = _colour_ids(list(elements))
    for _ in range(n):
        sig = [(el, tuple(sorted(color[j] for j in adj[i]))) for i, el in enumerate(elements)]
        ids: dict[tuple, int] = {}
        new = [ids.setdefault(s, len(ids)) for s in sig]
        stable = _partition(new) == _partition(color)
        color = new
        if stable:
            break
    groups: dict[int, list[int]] = {}
    for i, c in enumerate(color):
        groups.setdefault(int(c), []).append(i)
    return [tuple(sorted(g)) for g in sorted(groups.values(), key=lambda g: g[0])]


def _colour_ids(color: list) -> list[int]:
    ids: dict = {}
    return [ids.setdefault(c, len(ids)) for c in color]


def _partition(ids) -> set[frozenset]:
    groups: dict[int, set[int]] = {}
    for i, c in enumerate(ids):
        groups.setdefault(c, set()).add(i)
    return {frozenset(g) for g in groups.values()}


def dipole(xyz_bohr, q) -> np.ndarray:
    """Dipole moment mu = sum_i q_i r_i, xyz in bohr and q in e, so mu is in e*bohr
    (multiply by DEBYE_PER_E_BOHR for Debye)."""
    x = np.asarray(xyz_bohr, dtype=float)
    qq = np.asarray(q, dtype=float)
    if x.ndim != 2 or x.shape[1] != 3 or qq.shape != (len(x),):
        raise ValueError(f"expected xyz (N, 3) and q (N,), got {x.shape} and {qq.shape}")
    return qq @ x


def rrms(A, V, q) -> float:
    """Relative RMS of the fit: sqrt(sum (A q - V)^2 / sum V^2)."""
    A = np.asarray(A, dtype=float)
    V = np.asarray(V, dtype=float)
    r = A @ np.asarray(q, dtype=float) - V
    denom = float(V @ V)
    if denom == 0.0:
        raise ValueError("V is identically zero; RRMS undefined")
    return float(np.sqrt(float(r @ r) / denom))


def sha256_inputs(xyz_text: str, method: str, basis: str, charge: int, scales, density) -> str:
    """Provenance hash over the XYZ input, level, basis, charge and surface parameters."""
    h = hashlib.sha256()
    for part in (xyz_text, method, basis, repr(charge), repr(tuple(scales)), repr(density)):
        h.update(part.encode("utf-8"))
        h.update(b"\0")
    return h.hexdigest()


# --- Psi4 drivers (only run inside the ucmd-psi4 image; psi4 imported per function) ---


def _psi4_molecule(atoms: list[Atom], charge: int):
    import psi4

    body = "\n".join(f"{el} {x:.8f} {y:.8f} {z:.8f}" for el, x, y, z in atoms)
    return psi4.geometry(f"{charge} 1\n{body}\nunits angstrom\nno_reorient\nno_com\nsymmetry c1\n")


def _optimize_psi4(atoms: list[Atom], method: str, basis: str, charge: int) -> list[Atom]:
    """Optimize at METHOD/BASIS (scf_type df); returns (el, x, y, z) rows in Å."""
    import psi4

    psi4.set_options({"basis": basis, "scf_type": "df", "geom_maxiter": 300})
    m = _psi4_molecule(atoms, charge)
    psi4.optimize(method, molecule=m)
    rows = (r.split() for r in m.save_string_xyz().splitlines()[1:])
    return [(r[0].capitalize(), float(r[1]), float(r[2]), float(r[3])) for r in rows]


def _scf_wfn(atoms: list[Atom], method: str, basis: str, charge: int, options: dict | None):
    import psi4

    opts = {"basis": basis, "scf_type": "df"}
    opts.update(options or {})
    psi4.set_options(opts)
    _, wfn = psi4.energy(method, molecule=_psi4_molecule(atoms, charge), return_wfn=True)
    return wfn


def _esp_from_wfn(wfn, points_bohr) -> np.ndarray:
    """ESP at the points (bohr), hartree/e, via oeprop GRID_ESP.

    [to be checked against the Psi4 1.9.1 manual: the OEProp call signature, the "GRID_ESP"
    property name, the grid file name (grid.dat), its units (bohr), and whether the result
    lands in grid_esp.dat (4th column) or in a wfn variable].
    """
    import psi4

    pts = np.asarray(points_bohr, dtype=float)
    Path(GRID_FILE).write_text(
        "".join(f"{x:.12f} {y:.12f} {z:.12f}\n" for x, y, z in pts), encoding="utf-8"
    )
    oe = psi4.core.OEProp(wfn)
    oe.add("GRID_ESP")
    oe.compute()
    grid_esp = Path(GRID_ESP_FILE)
    if grid_esp.exists():
        rows = [ln.split() for ln in grid_esp.read_text().splitlines() if ln.split()]
        esp = np.array([float(r[3]) for r in rows], dtype=float)
    else:
        esp = np.array(wfn.variable("GRID_ESP"), dtype=float).reshape(-1)  # [to be checked]
    if esp.shape != (len(pts),):
        raise RuntimeError(
            f"GRID_ESP returned {esp.shape[0]} values for {len(pts)} points "
            "[to be checked against the Psi4 1.9.1 manual: grid file format and units]"
        )
    return esp


def esp_psi4(
    geometry: list[Atom],
    method: str,
    basis: str,
    points_bohr,
    charge: int = 0,
    options: dict | None = None,
) -> np.ndarray:
    """ESP (hartree/e) at the given points (bohr) from one SCF and one GRID_ESP evaluation."""
    wfn = _scf_wfn(geometry, method, basis, charge, options)
    return _esp_from_wfn(wfn, points_bohr)


def _dipole_from_wfn(wfn) -> np.ndarray:
    """SCF dipole in e*bohr [to be checked against the Psi4 1.9.1 manual: the "SCF DIPOLE"
    variable name and units; same route as polarizability.py]."""
    return np.array(wfn.variable("SCF DIPOLE"), dtype=float).reshape(-1)[:3]


def run(
    molecule: str,
    xyz_path: Path,
    charge: int,
    method: str,
    basis: str,
    out_path: Path,
    toml_path: Path | None = None,
    scales: tuple[float, ...] = DEFAULT_SCALES,
    density_per_ang2: float = DEFAULT_DENSITY_PER_ANG2,
    stage2: bool = True,
) -> dict:
    """Optimize → surface → ESP → two-stage RESP fit → charge JSON, plus provenance."""
    import psi4

    t0 = time.time()
    atoms = read_xyz(xyz_path)
    elements = [el for el, *_ in atoms]
    names = None
    if toml_path is not None:
        top = read_builder_toml(toml_path)
        if top["elements"] != elements:
            raise ValueError(
                f"{toml_path}: atom order differs from {xyz_path} (no silent reordering): "
                f"TOML has {top['elements']}, XYZ has {elements}"
            )
        if top["formal_charge"] != charge:
            raise ValueError(
                f"{toml_path}: formal_charge {top['formal_charge']} != --charge {charge}"
            )
        names, bonds = top["names"], top["bonds"]
    else:
        bonds = covalent_bonds([[x, y, z] for _, x, y, z in atoms], elements)
    ref = _optimize_psi4(atoms, method, basis, charge)
    xyz_ang = np.array([[x, y, z] for _, x, y, z in ref])
    xyz_bohr = xyz_ang * BOHR_PER_ANGSTROM
    pts_ang = surface_points(xyz_ang, elements, scales, density_per_ang2)
    pts_bohr = pts_ang * BOHR_PER_ANGSTROM
    wfn = _scf_wfn(ref, method, basis, charge, None)
    esp = _esp_from_wfn(wfn, pts_bohr)
    mu_qm = _dipole_from_wfn(wfn)
    A = esp_design_matrix(pts_bohr, xyz_bohr)
    equiv = equivalence_groups(elements, bonds)
    if stage2:
        q, info = resp_two_stage(A, esp, elements, bonds, charge, equiv)
        stage2_free = [int(i) for i in np.flatnonzero(info["stage2_free"])]
    else:
        heavy = [i for i, el in enumerate(elements) if el != "H"]
        q = fit_charges(
            A, esp, charge, equiv,
            restraint={"a": RESP_STAGE1_A, "b": RESP_B, "atoms": heavy},
        )
        stage2_free = None
    total = float(q.sum())
    if abs(total - charge) > 1e-8:
        raise RuntimeError(f"the fit missed the total charge: {total} != {charge}")
    mu_fit = dipole(xyz_bohr, q)
    digest = sha256_inputs(
        Path(xyz_path).read_text(encoding="utf-8"), method, basis, charge, scales,
        density_per_ang2,
    )
    result = {
        "format": FORMAT,
        "format_version": FORMAT_VERSION,
        "molecule": molecule,
        "atom_names": names,
        "elements": elements,
        "charges": [round(float(v), 8) for v in q],
        "total_charge": charge,
        "total_charge_fitted": round(total, 12),
        "dipole_qm_debye": [round(float(v), 8) for v in mu_qm * DEBYE_PER_E_BOHR],
        "dipole_fit_debye": [round(float(v), 8) for v in mu_fit * DEBYE_PER_E_BOHR],
        "dipole_absdiff_debye": round(
            float(np.linalg.norm(mu_qm - mu_fit)) * DEBYE_PER_E_BOHR, 8
        ),
        "rrms": round(rrms(A, esp, q), 8),
        "n_surface_points": len(pts_ang),
        "surface": {
            "type": "Merz-Kollman/Singh-Kollman layered vdW, Fibonacci spirals",
            "scales": list(scales),
            "density_per_ang2": density_per_ang2,
            "vdw_radii": VDW_RADII_SOURCE,
            "reference": "Singh & Kollman, J. Comput. Chem. 5, 437 (1984) [to be ledgered]",
        },
        "restraint": {
            "form": "a * sum_nonH(sqrt(q^2 + b^2) - b)",
            "stage1_a": RESP_STAGE1_A,
            "stage2_a": RESP_STAGE2_A if stage2 else None,
            "b": RESP_B,
            "reference": "Bayly et al., J. Phys. Chem. 97, 10269 (1993) [to be ledgered]",
        },
        "equivalence_groups": [list(g) for g in equiv],
        "stage2_free_atoms": stage2_free,
        "method": method,
        "basis": basis,
        "charge": charge,
        "scf_type": "df",
        "pcm_epsilon": None,
        "geometry": f"optimized at {method}/{basis}, no_reorient no_com",
        "optimized_xyz": f"{len(ref)}\n\n"
        + "\n".join(f"{el} {x:.8f} {y:.8f} {z:.8f}" for el, x, y, z in ref),
        "sha256_inputs": digest,
        "wall_s": round(time.time() - t0, 1),
        "psi4": psi4.__version__,
    }
    Path(out_path).write_text(json.dumps(result, indent=1) + "\n", encoding="utf-8")
    return result


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--molecule", required=True, help="molecule type name, e.g. EC")
    ap.add_argument("--xyz", type=Path, required=True, help="start geometry")
    ap.add_argument(
        "--toml",
        type=Path,
        default=None,
        help="builder molecule TOML: atom names/order and bonds; the XYZ must be in the "
        "same (topology) atom order",
    )
    ap.add_argument("--charge", type=int, default=0, help="-1 for PF6-")
    ap.add_argument("--method", default="wb97x-d", help="open question: classic RESP is HF")
    ap.add_argument("--basis", default="aug-cc-pvdz", help="open question: classic RESP is 6-31G*")
    ap.add_argument("--scales", default=",".join(str(s) for s in DEFAULT_SCALES),
                    help="comma-separated vdW scales of the surface layers")
    ap.add_argument("--density", type=float, default=DEFAULT_DENSITY_PER_ANG2,
                    help="surface point density, points/Å²")
    ap.add_argument("--no-stage2", action="store_true", help="stop after the stage-1 fit")
    ap.add_argument(
        "--pcm-epsilon",
        type=float,
        default=None,
        help="reserved for RESP2-style gas/PCM averaging (Schauperl et al. 2020 "
        "[to be ledgered]); NOT implemented, only the gas-phase path exists",
    )
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--memory", default="6 GB")
    ap.add_argument("--out", type=Path, required=True, help="charge JSON, e.g. EC_resp.json")
    args = ap.parse_args()
    if args.pcm_epsilon is not None:
        ap.error(
            "--pcm-epsilon is a reserved placeholder: RESP2-style gas/PCM averaging "
            "(Schauperl et al. 2020 [to be ledgered]) is not implemented; "
            "only the gas-phase path exists"
        )
    import psi4

    psi4.set_num_threads(args.threads)
    psi4.set_memory(args.memory)
    psi4.core.set_output_file(str(args.out.with_suffix("")) + ".out", False)
    run(
        args.molecule,
        args.xyz,
        args.charge,
        args.method,
        args.basis,
        args.out,
        toml_path=args.toml,
        scales=tuple(float(s) for s in args.scales.split(",")),
        density_per_ang2=args.density,
        stage2=not args.no_stage2,
    )


if __name__ == "__main__":
    main()
