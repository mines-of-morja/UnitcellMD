"""Conformer energy gaps of M1's EMC and DMC against the QM minima of POL-R1 (see README.md).

    tools/oracle/.venv/bin/python conformers.py OUT/EMC.ucsys OUT/DMC.ucsys [-o result.json]
"""

from __future__ import annotations

import argparse
import dataclasses
import json
import sys
from pathlib import Path

import numpy as np
import openmm as mm
from openmm import unit

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "tools/oracle"))
from oracle import load_topology, molecular_system  # noqa: E402

# CODATA 2018: E_h N_A in kJ/mol
HARTREE_KJMOL = 4.3597447222071e-18 * 6.02214076e23 / 1e3
KCAL_IN_KJ = 4.184
LIMIT_KJMOL = 1.0 * KCAL_IN_KJ
LOST_DEG = 30.0
MINIMIZER_TOLERANCE = 1e-6  # kJ/mol/nm


def dihedral_deg(p: np.ndarray, i: int, j: int, k: int, l: int) -> float:  # noqa: E741
    b0, b1, b2 = p[i] - p[j], p[k] - p[j], p[l] - p[k]
    b1 = b1 / np.linalg.norm(b1)
    v, w = b0 - (b0 @ b1) * b1, b2 - (b2 @ b1) * b1
    return float(np.degrees(np.arctan2(np.cross(b1, v) @ w, v @ w)))


def angle_change(a: float, b: float) -> float:
    """Smallest absolute difference of two angles in degrees."""
    return abs((a - b + 180.0) % 360.0 - 180.0)


def heavy_torsions(bonds, elements) -> list[tuple[int, int, int, int]]:
    heavy = {i for i, e in enumerate(elements) if e != "H"}
    nb: dict[int, set[int]] = {i: set() for i in heavy}
    for a, b in bonds:
        if a in heavy and b in heavy:
            nb[a].add(b)
            nb[b].add(a)
    return [
        (i, j, k, l)
        for j in sorted(heavy)
        for k in sorted(nb[j])
        if j < k
        for i in sorted(nb[j] - {k})
        for l in sorted(nb[k] - {j})  # noqa: E741
        if i != l
    ]


def minimize(system: mm.System, pos_nm: np.ndarray) -> tuple[float, float, np.ndarray]:
    """Energy at the start, energy at the minimum (kJ/mol), positions at the minimum (nm)."""
    ctx = mm.Context(system, mm.VerletIntegrator(0.001), mm.Platform.getPlatformByName("Reference"))
    ctx.setPositions(pos_nm)
    kj = unit.kilojoule_per_mole
    e0 = ctx.getState(getEnergy=True).getPotentialEnergy().value_in_unit(kj)
    mm.LocalEnergyMinimizer.minimize(ctx, MINIMIZER_TOLERANCE, 0)
    st = ctx.getState(getEnergy=True, getPositions=True)
    pos = np.array(st.getPositions(asNumpy=True).value_in_unit(unit.nanometer))
    return e0, st.getPotentialEnergy().value_in_unit(kj), pos


def compare(package: Path) -> dict:
    top = load_topology(package)
    spec = json.loads((package / "system.json").read_text())
    (mol,) = spec["molecule_types"].keys()
    qm = json.loads((ROOT / f"tools/qm/results/r1_minima_{mol}.json").read_text())
    atoms = spec["molecule_types"][mol]["atoms"]
    if [a["name"] for a in atoms] != qm["names"] or [a["element"] for a in atoms] != qm["elements"]:
        raise ValueError(f"{mol}: atom order of the package differs from the QM file")
    system = molecular_system(dataclasses.replace(top, cell_nm=None))
    torsions = heavy_torsions([(b[0], b[1]) for b in top.bonds], qm["elements"])

    rows = {}
    for name in qm["unique"]:
        c = qm["conformers"][name]
        start = np.array(c["opt"]["xyz_angstrom"], dtype=float) / 10.0
        _, e_min, pos = minimize(system, start)
        moved = max(angle_change(dihedral_deg(start, *t), dihedral_deg(pos, *t)) for t in torsions)
        rows[name] = {
            "e_model": e_min,
            "e_qm": c["desc"]["energy_hartree"] * HARTREE_KJMOL,
            "e_qm_opt_level": c["opt"]["energy_hartree"] * HARTREE_KJMOL,
            "max_torsion_change_deg": moved,
        }
    ref = dict(rows[qm["lowest"]])
    out = {}
    for name, r in rows.items():
        gap = {k: r[k] - ref[k] for k in ("e_model", "e_qm", "e_qm_opt_level")}
        out[name] = {
            "gap_model_kjmol": gap["e_model"],
            "gap_m062x_atz_kjmol": gap["e_qm"],
            "gap_b3lypd3_svp_kjmol": gap["e_qm_opt_level"],
            "model_minus_qm_kjmol": gap["e_model"] - gap["e_qm"],
            "max_torsion_change_deg": r["max_torsion_change_deg"],
            "kept": r["max_torsion_change_deg"] <= LOST_DEG,
        }
    ok = all(r["kept"] and abs(r["model_minus_qm_kjmol"]) <= LIMIT_KJMOL for r in out.values())
    return {"reference": qm["lowest"], "conformers": out, "reading": "A" if ok else "B"}


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("packages", nargs="+", type=Path)
    ap.add_argument("-o", "--out", type=Path)
    a = ap.parse_args()
    res = {p.stem: compare(p) for p in a.packages}
    res["openmm"] = mm.version.version
    text = json.dumps(res, indent=1) + "\n"
    if a.out:
        a.out.write_text(text)
    print(text, end="")


if __name__ == "__main__":
    main()
