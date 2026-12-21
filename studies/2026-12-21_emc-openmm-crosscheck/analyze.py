"""Analysis of the EMC cross-check (README §4): the same code for both arms.

Per run, after the 50 ps skip: D of EMC by `ucmd_analysis.transport.diffusion` (centres of mass, barycentric frame, five
blocks, default fit window) and T_com by V-1's `com_temperature` (ADR 0020's check). Per arm: mean and standard error
over the three runs. Ratio r = D_OpenMM / D_ucmd and the reading fixed in README §5.

    ucmd-analysis/.venv/bin/python <study>/analyze.py --root . --ref-runs ~/ucmd-runs/2026-12-21_emc-openmm-crosscheck/runs \
        --out result.json
"""

from __future__ import annotations

import argparse
import importlib.util
import json
import math
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
T0_K = 298.15  # V-1's EMC temperature
SKIP_PS = 50.0  # V-1's skip
T_TOLERANCE_K = 0.5  # ADR 0020: T_com within 2 SE or 0.5 K of T0
RUNS = ("1", "2", "3")
N_FRAMES = 601  # 600 ps, a frame every ps, including step 0
SMALL = 0.10  # README §5, reading B/C boundary (proposed; the author confirms before the result is read)


def _v1():
    spec = importlib.util.spec_from_file_location("v1", HERE.parent / "2026-11-28_v1-viscosity-gk" / "analyze.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def analyse_run(traj: Path) -> dict:
    import h5py
    from ucmd_analysis.io import read_h5md
    from ucmd_analysis.transport import diffusion

    with h5py.File(traj, "r") as fh:
        t = fh["particles/all/position/time"][()]
    start = int(np.searchsorted(t, t[0] + SKIP_PS - 1e-9))
    tr = read_h5md(traj, start=start)
    name = next(iter(tr.system.species))
    d = diffusion(tr, T0_K, species=[name])[f"D_{name}_m2_per_s"]
    tc = _v1().com_temperature(traj, SKIP_PS)
    return {
        "trajectory_frames": len(t),
        "species": name,
        "D_m2_per_s": d["mean"],
        "D_block_sem_m2_per_s": d["sem"],
        "T_com_K": None if tc is None else tc[0],
        "T_com_se_K": None if tc is None else tc[1],
        "T_com_ok": tc is not None and abs(tc[0] - T0_K) <= max(2 * tc[1], T_TOLERANCE_K),
    }


def mean_se(values: list[float]) -> tuple[float, float]:
    a = np.asarray(values, dtype=float)
    return float(a.mean()), float(a.std(ddof=1) / math.sqrt(len(a)))


def ratio(ref: tuple[float, float], ucmd: tuple[float, float]) -> tuple[float, float]:
    """r = ref/ucmd with first-order error propagation of independent standard errors."""
    r = ref[0] / ucmd[0]
    return r, r * math.hypot(ref[1] / ref[0], ucmd[1] / ucmd[0])


def reading(r: float, se: float) -> str:
    """README §5: A within 2 SE of 1; B outside 2 SE but within 10 %; C outside both."""
    if abs(r - 1.0) <= 2 * se:
        return "A"
    if abs(r - 1.0) <= SMALL:
        return "B"
    return "C"


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", type=Path, required=True, help="UnitcellMD checkout with V-1's runs")
    ap.add_argument("--ref-runs", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()
    v1_runs = args.root / "studies" / "2026-11-28_v1-viscosity-gk" / "runs"
    arms: dict[str, dict] = {"ucmd": {}, "openmm": {}}
    problems = []
    for n in RUNS:
        arms["ucmd"][f"emc_s{n}a"] = analyse_run(v1_runs / f"emc_s{n}a" / "out" / "trajectory.h5")
        ref_dir = args.ref_runs / f"s{n}"
        ident = json.loads((ref_dir / "identity.json").read_text())
        res = analyse_run(ref_dir / "trajectory.h5")
        res["identity"] = ident
        arms["openmm"][f"s{n}"] = res
        if not ident["ok"]:
            problems.append(f"s{n}: identity check failed")
    for arm, runs in arms.items():
        for run, res in runs.items():
            if res["trajectory_frames"] != N_FRAMES:
                problems.append(f"{arm} {run}: {res['trajectory_frames']} frames, expected {N_FRAMES}")
            if not res["T_com_ok"]:
                problems.append(f"{arm} {run}: T_com {res['T_com_K']} K outside the ADR 0020 band")
    summary = {arm: mean_se([r["D_m2_per_s"] for r in runs.values()]) for arm, runs in arms.items()}
    r, se = ratio(summary["openmm"], summary["ucmd"])
    out = {
        "T0_K": T0_K,
        "skip_ps": SKIP_PS,
        "runs": arms,
        "D_ucmd_m2_per_s": summary["ucmd"],
        "D_openmm_m2_per_s": summary["openmm"],
        "ratio_openmm_over_ucmd": [r, se],
        "valid": not problems,
        "problems": problems,
        "reading": reading(r, se) if not problems else None,
    }
    args.out.write_text(json.dumps(out, indent=1) + "\n")
    print(f"D_EMC ucmd   {summary['ucmd'][0]:.4e} ± {summary['ucmd'][1]:.1e} m²/s")
    print(f"D_EMC OpenMM {summary['openmm'][0]:.4e} ± {summary['openmm'][1]:.1e} m²/s")
    print(f"ratio {r:.4f} ± {se:.4f}; valid {not problems}; reading {out['reading']}")
    for p in problems:
        print("  ", p)
    return 0


if __name__ == "__main__":
    sys.exit(main())
