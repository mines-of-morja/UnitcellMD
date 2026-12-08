"""Polarizability α and its Cartesian derivatives ∂α/∂x of one molecule, for the Raman route B of
design A10 (docs/design/A8-spectra-and-stefan-maxwell.md §5, decision D1 of
docs/decisions/delegated-2026-12-03.md: ωB97X-D/aug-cc-pVDZ). Runs in the Psi4 image:

    bash tools/qm/run_psi4.sh tools/qm/raman_alpha.py PACKAGE.ucsys MOLECULE OUT.json [--basis B] [--threads N]

- The start geometry is the first molecule of type MOLECULE in the system package, in the force
  field's atom order, so that row k of ∂α/∂x belongs to atom k of the MD template. Charge: the
  template's formal charge.
- Geometry optimization at the level, then the static dipole polarizability (CPKS) at the minimum
  and at ±h along each Cartesian coordinate (central differences, h = 0.005 Å).
- Output (JSON): elements, x_ref_nm (optimized, template order), alpha0_au (3×3), dalpha_dx_au_per_bohr
  (3N×3×3), level, h, Psi4 version, wall time. Atomic units for α (e² a₀² / E_h).

Status 2026-12-08: smoke test only (PF6, STO-3G, no optimization, 2 threads, shared CPU: 473 s;
translation check 7e-4 au/bohr against max |∂α/∂x| 6.6). Not run at the production level: the spectra
segment (studies/2026-12-08_gruber-vc-spectra §4) shows the force field's band positions are off and carry
no solvation shift, so intensities alone would not make the MD comparable with Raman.

No experimental number enters. The result is analysis input (design §5.2: analysis-private file).
"""

from __future__ import annotations

import argparse
import json
import time
from pathlib import Path

import numpy as np
import psi4

ANGSTROM_PER_BOHR = (
    psi4.constants.bohr2angstroms
)  # Psi4's own CODATA value, consistent with its geometry
H_ANGSTROM = 0.005


def template(package: Path, name: str) -> tuple[list[str], np.ndarray, int]:
    doc = json.loads((package / "system.json").read_text())
    t = doc["molecule_types"][name]
    start = 0
    for comp in doc["components"]:
        if comp["molecule_type"] == name:
            break
        start += comp["count"] * len(doc["molecule_types"][comp["molecule_type"]]["atoms"])
    x = np.load(package / "positions.npy")[start : start + len(t["atoms"])]
    cell = np.asarray(doc["cell_nm"])
    if np.count_nonzero(cell - np.diag(np.diag(cell))):
        raise SystemExit("raman_alpha: only orthorhombic cells are handled")
    edge = np.diag(cell)
    d = x - x[0]
    x = (x[0] + d - edge * np.round(d / edge)) * 10.0  # whole molecule (minimum image to atom 0), Å
    x = x - x.mean(axis=0)
    return [a["element"] for a in t["atoms"]], x, round(t.get("formal_charge_e", 0))


def geometry(elements: list[str], x_ang: np.ndarray, charge: int) -> psi4.core.Molecule:
    lines = [f"{charge} 1"] + [
        f"{e} {a:.10f} {b:.10f} {c:.10f}" for e, (a, b, c) in zip(elements, x_ang, strict=True)
    ]
    lines += ["units angstrom", "symmetry c1", "no_reorient", "no_com"]
    return psi4.geometry("\n".join(lines))


def alpha(mol: psi4.core.Molecule, level: str) -> np.ndarray:
    psi4.properties(level, molecule=mol, properties=["DIPOLE_POLARIZABILITIES"])
    v = psi4.core.variables()
    out = np.array([[v[f"DIPOLE POLARIZABILITY {a}{b}"] for b in "XYZ"] for a in "XYZ"])
    psi4.core.clean()
    psi4.core.clean_variables()
    return 0.5 * (out + out.T)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("package", type=Path)
    ap.add_argument("molecule")
    ap.add_argument("out", type=Path)
    ap.add_argument("--level", default="wb97x-d")
    ap.add_argument("--basis", default="aug-cc-pvdz")
    ap.add_argument("--threads", type=int, default=8)
    ap.add_argument(
        "--no-opt", action="store_true", help="skip the optimization (smoke tests only)"
    )
    a = ap.parse_args()
    t0 = time.time()
    psi4.set_memory("8 GB")
    psi4.set_num_threads(a.threads)
    psi4.core.set_output_file(str(a.out.with_suffix(".psi4.out")), False)
    psi4.set_options({"basis": a.basis, "scf_type": "df", "e_convergence": 1e-10, "d_convergence": 1e-9,
                      "solver_convergence": 1e-8})  # fmt: skip
    elements, x, charge = template(a.package, a.molecule)
    mol = geometry(elements, x, charge)
    if not a.no_opt:
        psi4.set_options({"g_convergence": "gau_tight"})
        psi4.optimize(a.level, molecule=mol)
        psi4.core.clean()
    x_ref = (
        np.asarray(mol.geometry().np) * ANGSTROM_PER_BOHR
    )  # Å, template order (no reorientation)
    a0 = alpha(geometry(elements, x_ref, charge), a.level)
    n = len(elements)
    da = np.zeros((3 * n, 3, 3))
    h_bohr = H_ANGSTROM / ANGSTROM_PER_BOHR
    for k in range(3 * n):
        plus, minus = x_ref.copy(), x_ref.copy()
        plus[k // 3, k % 3] += H_ANGSTROM
        minus[k // 3, k % 3] -= H_ANGSTROM
        da[k] = (alpha(geometry(elements, plus, charge), a.level)
                 - alpha(geometry(elements, minus, charge), a.level)) / (2 * h_bohr)  # fmt: skip
    rot_check = float(
        np.abs(da.reshape(n, 3, 3, 3).sum(axis=0)).max()
    )  # translation invariance: Σ_atoms ∂α/∂x = 0
    a.out.write_text(json.dumps({
        "molecule": a.molecule, "package": str(a.package), "elements": elements, "charge_e": charge,
        "x_ref_nm": (x_ref / 10.0).tolist(), "alpha0_au": a0.tolist(), "dalpha_dx_au_per_bohr": da.tolist(),
        "level": f"{a.level}/{a.basis}", "h_angstrom": H_ANGSTROM, "optimized": not a.no_opt,
        "translation_check_au_per_bohr": rot_check, "psi4_version": psi4.__version__,
        "wall_s": time.time() - t0}, indent=1))  # fmt: skip
    print(
        f"{a.molecule}: alpha_iso = {np.trace(a0) / 3:.3f} au, translation check {rot_check:.2e}, {time.time() - t0:.0f} s"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
