"""D2: which energy term carries M1's EMC cohesion? (README.)

Per liquid frame: E_inter,term = E_liquid,term − Σ_molecules E_molecule-alone,term, every molecule alone in its own
liquid conformation (oracle `molecular_system`, Reference platform). Bonded terms cancel exactly; Coulomb (PME) and
LJ (truncated at the cutoff, plus the analytic tail) remain.

Three steps, three environments (the oracle venv has OpenMM but not h5py; the analysis venv the reverse):

    ucmd-analysis/.venv/bin/python cohesion_terms.py extract --root UNITCELLMD --out FRAMES_DIR
    tools/oracle/.venv/bin/python   cohesion_terms.py compute --root UNITCELLMD --frames FRAMES_DIR --out terms.json
    ucmd-analysis/.venv/bin/python cohesion_terms.py report  --terms terms.json --out result.json
"""

from __future__ import annotations

import argparse
import json
import math
import shutil
import sys
import tempfile
from pathlib import Path

import numpy as np

V1 = Path("studies/2026-11-28_v1-viscosity-gk")
RUNS = ("1", "2", "3")
TIMES_PS = tuple(range(100, 601, 50))  # 11 frames per run, after V-1's 50 ps skip; 50 ps apart
CUTOFF_NM = 1.4  # V-1 run.toml
EWALD_TOLERANCE = 1e-5  # V-1 run.toml
T0_K = 298.15
CHARGE_SCALE = 1.14  # LigParGen's 1.14*CM1A-LBCC (package provenance; ADR 0009)
DHVAP_M1_SC7 = (53.17, 0.04)  # kJ/mol, SC-7 step 0 (STATUS 2026-11-27), gas and liquid runs at 1 fs
DHVAP_TARGET = (40.5, 1.0)  # kJ/mol, SC-7's target (STATUS 2026-11-28: "sources unchecked")


# --- step 1: frames (analysis venv) -----------------------------------------------------------------------------------


def extract(root: Path, out: Path) -> None:
    import h5py

    out.mkdir(parents=True, exist_ok=True)
    for n in RUNS:
        with h5py.File(root / V1 / "runs" / f"emc_s{n}a" / "out" / "trajectory.h5", "r") as fh:
            t = fh["particles/all/position/time"][()]
            idx = [int(np.argmin(np.abs(t - x))) for x in TIMES_PS]
            pos = np.asarray(fh["particles/all/position/value"][idx], dtype=np.float64)
            box = np.asarray(fh["particles/all/box/edges/value"][idx], dtype=np.float64)
        np.savez(out / f"emc_s{n}a.npz", times_ps=t[idx], positions_nm=pos, boxes_nm=box)
        print(f"emc_s{n}a: {len(idx)} frames at {t[idx][0]:.0f}..{t[idx][-1]:.0f} ps")


# --- step 2: energies (oracle venv) -----------------------------------------------------------------------------------


def single_molecule_topology(oracle, pkg: Path, tmp: Path):
    """The package's first molecule type alone, without a box (same parameters, same exclusions and 1-4 pairs)."""
    doc = json.loads((pkg / "system.json").read_text(encoding="utf-8"))
    (name,) = {c["molecule_type"] for c in doc["components"]}
    n_atoms = len(doc["molecule_types"][name]["atoms"])
    doc = {**doc, "components": [{"molecule_type": name, "count": 1}], "cell_nm": None, "atom_count": n_atoms}
    d = tmp / "single.ucsys"
    d.mkdir(parents=True)
    (d / "system.json").write_text(json.dumps(doc))
    np.save(d / "positions.npy", np.zeros((n_atoms, 3)))
    return oracle.load_topology(d), n_atoms


def intermolecular_terms(oracle, liquid_system, molecule_system, n_per_mol: int, positions_nm: np.ndarray,
                         cell_nm: np.ndarray) -> dict[str, float]:  # fmt: skip
    """E_liquid,term − Σ E_molecule,term (kJ/mol) for every term of oracle.TERMS, molecules unwrapped as stored."""
    liquid = oracle.energy_terms(liquid_system, positions_nm, cell_nm)
    import openmm as mm

    context = mm.Context(molecule_system, mm.VerletIntegrator(0.001), mm.Platform.getPlatformByName("Reference"))
    alone = dict.fromkeys(oracle.TERMS.values(), 0.0)
    from openmm import unit

    for k in range(len(positions_nm) // n_per_mol):
        context.setPositions(positions_nm[k * n_per_mol : (k + 1) * n_per_mol])
        for group, name in oracle.TERMS.items():
            e = context.getState(getEnergy=True, groups={group}).getPotentialEnergy()
            alone[name] += e.value_in_unit(unit.kilojoule_per_mole)
    return {name: liquid[name] - alone[name] for name in oracle.TERMS.values()}


def compute(root: Path, frames: Path, out: Path) -> None:
    sys.path.insert(0, str(root / "tools" / "oracle"))
    import oracle

    results = {}
    with tempfile.TemporaryDirectory() as tmp:
        for n in RUNS:
            pkg = root / V1 / "packages" / f"emc_s{n}_0p5.ucsys"
            top = oracle.load_topology(pkg)
            liquid = oracle.molecular_system(top, cutoff_nm=CUTOFF_NM, lj_mode="truncate",
                                             ewald_tolerance=EWALD_TOLERANCE)  # fmt: skip
            mol_top, n_per_mol = single_molecule_topology(oracle, pkg, Path(tmp) / n)
            mol_sys = oracle.molecular_system(mol_top)
            lj_pkg = oracle.Package(top.name, top.positions_nm, top.cell_nm, top.masses_amu, top.charges_e,
                                    top.sigma_nm, top.epsilon_kjmol, top.combination_rule, top.pairs)  # fmt: skip
            tail = oracle.lj_dispersion_correction_types(lj_pkg, CUTOFF_NM)  # NVT: the volume is fixed
            data = np.load(frames / f"emc_s{n}a.npz")
            rows = []
            for t, x, box in zip(data["times_ps"], data["positions_nm"], data["boxes_nm"], strict=True):
                if not np.allclose(box, top.cell_nm, atol=1e-5):
                    raise ValueError(f"emc_s{n}a {t} ps: the box differs from the package's")
                terms = intermolecular_terms(oracle, liquid, mol_sys, n_per_mol, x, top.cell_nm)
                rows.append({"time_ps": float(t), **terms, "lj_tail": tail})
                print(f"emc_s{n}a {t:5.0f} ps: coulomb {terms['coulomb']:.1f}, lj {terms['lj']:.1f} kJ/mol", flush=True)
            results[f"emc_s{n}a"] = {"n_molecules": len(top.masses_amu) // n_per_mol, "frames": rows}
            shutil.rmtree(Path(tmp) / n)
    out.write_text(json.dumps(results, indent=1) + "\n")


# --- step 3: report (analysis venv) -----------------------------------------------------------------------------------


def mean_se(values) -> tuple[float, float]:
    a = np.asarray(values, dtype=float)
    return float(a.mean()), float(a.std(ddof=1) / math.sqrt(len(a)))


def per_molecule(run: dict) -> dict[str, float]:
    """Frame means of the intermolecular energy per molecule (kJ/mol): coulomb, lj (with tail), bonded check."""
    n = run["n_molecules"]
    f = run["frames"]
    coul = np.mean([r["coulomb"] for r in f]) / n
    lj = np.mean([r["lj"] + r["lj14"] + r["lj_tail"] for r in f]) / n
    bonded = max(abs(r[k]) for r in f for k in ("bond", "angle", "dihedral", "improper"))
    return {"coulomb": float(coul), "lj": float(lj), "total": float(coul + lj), "bonded_max_abs": float(bonded)}


def report(terms: dict) -> dict:
    from ucmd_analysis import constants as c

    runs = {name: per_molecule(run) for name, run in terms.items()}
    agg = {k: mean_se([r[k] for r in runs.values()]) for k in ("coulomb", "lj", "total")}
    rt = c.GAS_CONSTANT_KJ_PER_MOL_K * T0_K
    excess = DHVAP_M1_SC7[0] - DHVAP_TARGET[0]
    coul_scaling_part = -agg["coulomb"][0] * (1 - 1 / CHARGE_SCALE**2)  # at fixed structure: E_coul ∝ q²
    return {
        "per_run": runs,
        "per_molecule_kJ_mol": agg,
        "coulomb_share_of_cohesion": agg["coulomb"][0] / agg["total"][0],
        "dHvap_fixed_conformation_kJ_mol": -agg["total"][0] + rt,
        "dHvap_M1_SC7_kJ_mol": DHVAP_M1_SC7,
        "dHvap_target_kJ_mol": DHVAP_TARGET,
        "over_cohesion_kJ_mol": excess,
        "charge_scale": CHARGE_SCALE,
        "coulomb_from_charge_scaling_kJ_mol": coul_scaling_part,
        "charge_scaling_share_of_over_cohesion": coul_scaling_part / excess,
    }


def main() -> int:
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    e = sub.add_parser("extract")
    e.add_argument("--root", type=Path, required=True)
    e.add_argument("--out", type=Path, required=True)
    cpt = sub.add_parser("compute")
    cpt.add_argument("--root", type=Path, required=True)
    cpt.add_argument("--frames", type=Path, required=True)
    cpt.add_argument("--out", type=Path, required=True)
    r = sub.add_parser("report")
    r.add_argument("--terms", type=Path, required=True)
    r.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()
    if args.cmd == "extract":
        extract(args.root, args.out)
    elif args.cmd == "compute":
        compute(args.root, args.frames, args.out)
    else:
        res = report(json.loads(args.terms.read_text()))
        args.out.write_text(json.dumps(res, indent=1) + "\n")
        print(json.dumps(res["per_molecule_kJ_mol"]), "\n", {k: v for k, v in res.items() if k != "per_run"})
    return 0


if __name__ == "__main__":
    sys.exit(main())
