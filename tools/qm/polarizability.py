"""Static polarizabilities and their Cartesian derivatives from QM, per molecule (layer 0).

Ab-initio route of the polarizability goal (ADR 0024 draft): no experimental input. Runs inside
the Psi4 image (tools/qm/Dockerfile), validation only, like `li_binding_qm.py` and
`cluster_dft.py`: no component imports it.

    docker run --rm -u "$(id -u):$(id -g)" -e HOME=/tmp -e USER=psi4 -v "$PWD:/work" -w /work \
        ucmd-psi4:1.9.1 python polarizability.py --molecule EC --xyz EC.xyz \
        --method wb97x-d --basis aug-cc-pvdz --step 0.005 --out EC.npz

Per molecule (the A10 design note, docs/design/A10-raman.md §4):
1. the geometry is optimized at METHOD/BASIS (frozen core, scf_type df, no_reorient no_com, so
   the QM frame stays the input frame);
2. the static dipole polarizability alpha0 is taken by the finite-field route below;
3. one Cartesian coordinate at a time is displaced by ±h (6N displaced geometries, central
   differences, h = 0.005 Å [to be decided: A10 §4 halves the step on EC as the check]) and the
   polarizability is recomputed;
4. dalpha/dx of shape (3N, 3, 3) is assembled in atomic units and written, with alpha0, the
   reference geometry, masses and provenance, into one NPZ model file per molecule type (A10
   §3, analysis-private).

Finite-field alpha, which works for any SCF/DFT method without response keywords:
alpha_ij = d mu_i / d F_j from central differences of the dipole under a uniform field (Psi4
options perturb_h true, perturb_with dipole, perturb_dipole [Fx, Fy, Fz]) [to be checked
against the Psi4 1.9.1 manual: option names, the "SCF DIPOLE" variable name and the sign
convention of the field term]. Field step 0.002 a.u. [to be decided; mine]. One alpha therefore
costs 6 field-perturbed SCFs, one model 6 × (6N + 1) SCFs.

Units (A10 §3): alpha in bohr³, dalpha/dx in bohr² (alpha in bohr³, x in bohr), the reference
geometry in nm. Psi4 is only importable inside the image, so every psi4 import sits inside the
driver functions; the pure functions (displacements, assemble_derivative, symmetrize, model
I/O) are unit-tested on the host without Psi4.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import time
from pathlib import Path

import numpy as np

# CODATA 2018 (spec/units.md): bohr radius 5.29177210903e-11 m
ANGSTROM_PER_BOHR = 0.529177210903
BOHR_PER_ANGSTROM = 1.0 / ANGSTROM_PER_BOHR
FIELD_STEP_AU = 0.002  # field step for the finite-field alpha [to be decided; mine]

# conventional atomic weights (CIAAW abridged, amu) for the Eckart weighting (A10 §3)
MASSES_AMU = {"H": 1.008, "Li": 6.94, "C": 12.011, "O": 15.999, "F": 18.998, "P": 30.974}

FORMAT = "ucmd-raman-model"
FORMAT_VERSION = 1
UNITS = {"alpha": "a0^3", "dalpha_dx": "a0^2", "xyz": "nm"}

Atom = tuple[str, float, float, float]


def read_xyz(path: Path) -> list[Atom]:
    lines = Path(path).read_text(encoding="utf-8").splitlines()
    n = int(lines[0])
    rows = map(str.split, lines[2 : 2 + n])
    return [(r[0].capitalize(), float(r[1]), float(r[2]), float(r[3])) for r in rows]


def displacements(xyz_angstrom, step_angstrom: float):
    """6N central-difference geometries: (atom, axis, sign, geometry), geometry an (N, 3) array.

    Canonical order: index k = 3 * atom + axis, the +h geometry before the -h one, so the pair
    (alpha_plus[k], alpha_minus[k]) belongs to Cartesian coordinate k.
    """
    xyz = np.array(xyz_angstrom, dtype=float)
    if xyz.ndim != 2 or xyz.shape[1] != 3:
        raise ValueError(f"expected an (N, 3) geometry, got shape {xyz.shape}")
    out = []
    for atom in range(len(xyz)):
        for axis in range(3):
            for sign in (1.0, -1.0):
                g = xyz.copy()
                g[atom, axis] += sign * step_angstrom
                out.append((atom, axis, sign, g))
    return out


def assemble_derivative(alpha_plus, alpha_minus, step_bohr: float) -> np.ndarray:
    """Central differences: dalpha/dx[k] = (alpha_plus[k] - alpha_minus[k]) / (2 h), (3N, 3, 3).

    alpha in bohr³, x in bohr, so dalpha/dx is in bohr². O(h²) error; the leading term is the
    third derivative of alpha (quadratic terms cancel exactly in central differences).
    """
    ap, am = np.asarray(alpha_plus, dtype=float), np.asarray(alpha_minus, dtype=float)
    if ap.shape != am.shape:
        raise ValueError(f"alpha_plus {ap.shape} and alpha_minus {am.shape} differ")
    if ap.ndim != 3 or ap.shape[1:] != (3, 3):
        raise ValueError(f"expected (3N, 3, 3) polarizabilities, got {ap.shape}")
    if ap.shape[0] % 3:
        raise ValueError(f"the first axis must be 3N, got {ap.shape[0]}")
    if step_bohr <= 0:
        raise ValueError(f"step_bohr must be positive, got {step_bohr}")
    return (ap - am) / (2.0 * step_bohr)


def symmetrize(tensor: np.ndarray) -> np.ndarray:
    """(T + Tᵀ)/2 in the last two (tensor) indices: alpha and every dalpha/dx slice."""
    t = np.asarray(tensor, dtype=float)
    if t.shape[-2:] != (3, 3):
        raise ValueError(f"expected (..., 3, 3), got {t.shape}")
    return 0.5 * (t + np.swapaxes(t, -1, -2))


def check_symmetric(tensor: np.ndarray, tol: float | None = None) -> float:
    """Max |T - Tᵀ| over the tensor indices; raises ValueError above tol (if given)."""
    t = np.asarray(tensor, dtype=float)
    if t.shape[-2:] != (3, 3):
        raise ValueError(f"expected (..., 3, 3), got {t.shape}")
    asym = float(np.max(np.abs(t - np.swapaxes(t, -1, -2)))) if t.size else 0.0
    if tol is not None and asym > tol:
        raise ValueError(f"polarizability asymmetry {asym:.3e} a.u. above tolerance {tol:.3e}")
    return asym


def isotropic_mean(alpha) -> float:
    """Isotropic mean polarizability ᾱ = Tr(alpha)/3."""
    return float(np.trace(np.asarray(alpha, dtype=float)) / 3.0)


def sha256_inputs(xyz_text: str, method: str, basis: str, step_angstrom: float) -> str:
    """Provenance hash over the XYZ input, level, basis and finite-difference step (A10 §3)."""
    h = hashlib.sha256()
    for part in (xyz_text, method, basis, repr(step_angstrom)):
        h.update(part.encode("utf-8"))
        h.update(b"\0")
    return h.hexdigest()


def write_model(
    path,
    *,
    molecule_type,
    elements,
    xyz_ref_nm,
    masses_amu,
    alpha0_au,
    dalpha_dx_au,
    qm_method,
    qm_basis,
    qm_code,
    qm_frozen_core,
    fd_step_angstrom,
    inputs_sha256,
    fd_scheme="central",
) -> None:
    """One molecule's model file (A10 §3): NPZ with an embedded JSON metadata string."""
    elements = np.asarray(elements, dtype=str)
    xyz_ref_nm = np.asarray(xyz_ref_nm, dtype=float)
    masses_amu = np.asarray(masses_amu, dtype=float)
    alpha0_au = np.asarray(alpha0_au, dtype=float)
    dalpha_dx_au = np.asarray(dalpha_dx_au, dtype=float)
    n = len(elements)
    if xyz_ref_nm.shape != (n, 3):
        raise ValueError(f"xyz_ref_nm must be (N, 3) = ({n}, 3), got {xyz_ref_nm.shape}")
    if masses_amu.shape != (n,):
        raise ValueError(f"masses_amu must be (N,) = ({n},), got {masses_amu.shape}")
    if alpha0_au.shape != (3, 3):
        raise ValueError(f"alpha0_au must be (3, 3), got {alpha0_au.shape}")
    if dalpha_dx_au.shape != (3 * n, 3, 3):
        raise ValueError(f"dalpha_dx_au must be (3N, 3, 3), got {dalpha_dx_au.shape}")
    metadata = {
        "units": UNITS,
        "qm_method": qm_method,
        "qm_basis": qm_basis,
        "qm_code": qm_code,
        "qm_frozen_core": bool(qm_frozen_core),
        "fd_step_angstrom": float(fd_step_angstrom),
        "fd_scheme": fd_scheme,
        "sha256_inputs": inputs_sha256,
    }
    np.savez(
        Path(path),
        format=FORMAT,
        format_version=FORMAT_VERSION,
        molecule_type=molecule_type,
        elements=elements,
        xyz_ref_nm=xyz_ref_nm,
        masses_amu=masses_amu,
        alpha0_au=alpha0_au,
        dalpha_dx_au=dalpha_dx_au,
        metadata=json.dumps(metadata),
    )


def read_model(path) -> dict:
    """Read a model file of write_model; the JSON metadata is merged into the returned dict."""
    with np.load(Path(path), allow_pickle=False) as npz:
        fmt = str(npz["format"].item())
        version = int(npz["format_version"].item())
        if fmt != FORMAT or version != FORMAT_VERSION:
            raise ValueError(f"{path}: not a {FORMAT} v{FORMAT_VERSION} file ({fmt} v{version})")
        meta = json.loads(str(npz["metadata"].item()))
        model = {
            "format": fmt,
            "format_version": version,
            "molecule_type": str(npz["molecule_type"].item()),
            "elements": [str(e) for e in npz["elements"]],
            "xyz_ref_nm": np.asarray(npz["xyz_ref_nm"], dtype=float),
            "masses_amu": np.asarray(npz["masses_amu"], dtype=float),
            "alpha0_au": np.asarray(npz["alpha0_au"], dtype=float),
            "dalpha_dx_au": np.asarray(npz["dalpha_dx_au"], dtype=float),
            **meta,
        }
    n = len(model["elements"])
    if model["dalpha_dx_au"].shape != (3 * n, 3, 3):
        raise ValueError(f"{path}: dalpha_dx_au shape does not match {n} elements")
    return model


def check_topology(model: dict, elements) -> None:
    """Refuse an atom-order mismatch (invariant 4, A10 §3): no silent reordering.

    `elements` is the molecule type's template atom order of the system package; on any
    mismatch the error names the molecule type and the first differing position.
    """
    given = [str(e) for e in elements]
    ref = list(model["elements"])
    if len(given) != len(ref):
        raise ValueError(
            f"{model['molecule_type']}: atom count differs, model {len(ref)} vs system {len(given)}"
        )
    for i, (a, b) in enumerate(zip(ref, given, strict=True)):
        if a != b:
            raise ValueError(
                f"{model['molecule_type']}: element mismatch at position {i}: model has {a}, "
                f"system has {b}"
            )


# --- Psi4 drivers (only run inside the ucmd-psi4 image; psi4 imported per function) ---


def _psi4_molecule(atoms: list[Atom], charge: int):
    import psi4

    body = "\n".join(f"{el} {x:.8f} {y:.8f} {z:.8f}" for el, x, y, z in atoms)
    return psi4.geometry(f"{charge} 1\n{body}\nunits angstrom\nno_reorient\nno_com\nsymmetry c1\n")


def optimize_psi4(
    atoms: list[Atom], level: str, basis: str, options: dict | None = None, charge: int = 0
) -> list[Atom]:
    """Optimize at LEVEL/BASIS (frozen core, scf_type df); returns (el, x, y, z) rows in Å."""
    import psi4

    opts = {"basis": basis, "scf_type": "df", "freeze_core": True, "geom_maxiter": 300}
    opts.update(options or {})
    psi4.set_options(opts)
    m = _psi4_molecule(atoms, charge)
    psi4.optimize(level, molecule=m)
    rows = (r.split() for r in m.save_string_xyz().splitlines()[1:])
    return [(r[0].capitalize(), float(r[1]), float(r[2]), float(r[3])) for r in rows]


def alpha_psi4(
    atoms: list[Atom],
    level: str,
    basis: str,
    options: dict | None = None,
    charge: int = 0,
    field_step_au: float = FIELD_STEP_AU,
) -> np.ndarray:
    """Static polarizability tensor (3, 3) in a.u. (bohr³) by the finite-field route.

    alpha_ij = d mu_i / d F_j from central differences of the dipole under a uniform field
    (perturb_h true, perturb_with dipole, perturb_dipole [Fx, Fy, Fz]) [to be checked against
    the Psi4 1.9.1 manual: option names, the "SCF DIPOLE" variable name and the sign convention
    of the field term]. Field step default 0.002 a.u. [to be decided; mine].
    """
    import psi4

    opts = {"basis": basis, "scf_type": "df", "freeze_core": True}
    opts.update(options or {})
    alpha = np.empty((3, 3))
    for j in range(3):
        mu = []
        for sign in (1.0, -1.0):
            field = [0.0, 0.0, 0.0]
            field[j] = sign * field_step_au
            psi4.set_options({**opts, "perturb_h": True, "perturb_with": "dipole",
                              "perturb_dipole": field})  # fmt: skip
            _, wfn = psi4.energy(level, molecule=_psi4_molecule(atoms, charge), return_wfn=True)
            mu.append(np.array(wfn.variable("SCF DIPOLE"), dtype=float).reshape(-1)[:3])
            psi4.core.clean()
        alpha[:, j] = (mu[0] - mu[1]) / (2.0 * field_step_au)
    return alpha


def run(
    molecule: str,
    xyz_path: Path,
    charge: int,
    method: str,
    basis: str,
    step_angstrom: float,
    out_path: Path,
    field_step_au: float = FIELD_STEP_AU,
    options: dict | None = None,
) -> dict:
    """Optimize → alpha0 → 6N displaced alphas → model file, plus a provenance JSON."""
    import psi4

    t0 = time.time()
    atoms = read_xyz(xyz_path)
    elements = [el for el, *_ in atoms]
    ref = optimize_psi4(atoms, method, basis, options=options, charge=charge)
    alpha0_raw = alpha_psi4(
        ref, method, basis, options=options, charge=charge, field_step_au=field_step_au
    )
    xyz_ref = np.array([[x, y, z] for _, x, y, z in ref])
    n = len(ref)
    a_plus = np.empty((3 * n, 3, 3))
    a_minus = np.empty((3 * n, 3, 3))
    for atom, axis, sign, geom in displacements(xyz_ref, step_angstrom):
        displaced = [(elements[i], *geom[i]) for i in range(n)]
        a = alpha_psi4(
            displaced, method, basis, options=options, charge=charge, field_step_au=field_step_au
        )
        (a_plus if sign > 0 else a_minus)[3 * atom + axis] = a
    step_bohr = step_angstrom * BOHR_PER_ANGSTROM
    dalpha_raw = assemble_derivative(a_plus, a_minus, step_bohr)
    asym = max(check_symmetric(alpha0_raw), check_symmetric(dalpha_raw))
    alpha0, dalpha = symmetrize(alpha0_raw), symmetrize(dalpha_raw)
    digest = sha256_inputs(Path(xyz_path).read_text(encoding="utf-8"), method, basis, step_angstrom)
    write_model(
        out_path,
        molecule_type=molecule,
        elements=elements,
        xyz_ref_nm=xyz_ref / 10.0,
        masses_amu=[MASSES_AMU[e] for e in elements],
        alpha0_au=alpha0,
        dalpha_dx_au=dalpha,
        qm_method=method,
        qm_basis=basis,
        qm_code=f"psi4 {psi4.__version__}",
        qm_frozen_core=True,
        fd_step_angstrom=step_angstrom,
        inputs_sha256=digest,
    )
    provenance = {
        "molecule": molecule,
        "method": method,
        "basis": basis,
        "charge": charge,
        "freeze_core": True,
        "fd_step_angstrom": step_angstrom,
        "fd_scheme": "central",
        "field_step_au": field_step_au,
        "n_atoms": n,
        "n_polarizability_jobs": 6 * n + 1,
        "n_field_scfs": 6 * (6 * n + 1),
        "alpha0_au": np.round(alpha0, 8).tolist(),
        "isotropic_alpha0_bohr3": round(isotropic_mean(alpha0), 6),
        "max_asymmetry_au": asym,
        "sha256_inputs": digest,
        "model": Path(out_path).name,
        "wall_s": round(time.time() - t0, 1),
        "psi4": psi4.__version__,
    }
    Path(out_path).with_suffix(".json").write_text(json.dumps(provenance, indent=1) + "\n")
    return provenance


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--molecule", required=True, help="molecule type name, e.g. EC")
    ap.add_argument("--xyz", type=Path, required=True, help="start geometry")
    ap.add_argument("--charge", type=int, default=0, help="-1 for PF6-")
    ap.add_argument("--method", default="wb97x-d")
    ap.add_argument("--basis", default="aug-cc-pvdz")
    ap.add_argument("--step", type=float, default=0.005, help="displacement step, Å")
    ap.add_argument(
        "--field-step",
        type=float,
        default=FIELD_STEP_AU,
        help="field step for the finite-field alpha, a.u. [to be decided; mine]",
    )
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--memory", default="6 GB")
    ap.add_argument("--out", type=Path, required=True, help="model file, e.g. EC.npz")
    args = ap.parse_args()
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
        args.step,
        args.out,
        field_step_au=args.field_step,
    )


if __name__ == "__main__":
    main()
