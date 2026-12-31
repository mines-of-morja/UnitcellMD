"""Neat DMC: D, viscosity and the readings of README.md section 4, written before the runs.

    HDF5_USE_FILE_LOCKING=FALSE ucmd-analysis/.venv/bin/python <this file> [--data DIR] [--step2 RESULT.json] [--out FILE]

D: ucmd_analysis.transport.diffusion as in the EMC cross-check of 2026-12-21, three runs, plus Yeh-Hummer with the arm's
own viscosity. Viscosity: V-1's analysis, unchanged. A run whose molecule centres miss T0 (ADR 0020) does not enter.
Density and heat of vaporization are cohesion step 2's (its result.json); they are not computed here.
"""

import argparse
import importlib.util
import json
import math
import sys
import tomllib
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
# Wei, Weldon & Wang 2026 (10.1021/acs.jctc.6c00942), Tables 1 and 2: OPLS-AA (CM1A), DMC, 298.15 K, GROMACS
OUTSIDE = {
    "D_YH_1e-9_m2_s": (0.75, 0.03),
    "eta_mPa_s": (1.37, 0.30),
    "dHvap_kJ_mol": (51.61, 0.04),
    "rho_g_cm3": (1.078, 0.0003),
}
DHVAP_BAND = 1.0  # kJ/mol, T7
N_SE = 3.0  # hypotheses.md of 2026-12-31_velcheck-causes


def load(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


v1 = load("v1", HERE.parent / "2026-11-28_v1-viscosity-gk/analyze.py")


def mean_se(x) -> tuple[float, float]:
    x = np.asarray(x, dtype=float)
    return float(x.mean()), float(x.std(ddof=1) / math.sqrt(len(x)))


def diffusion_run(path: Path, t0: float, skip_ps: float) -> dict:
    import h5py
    from ucmd_analysis.io import read_h5md
    from ucmd_analysis.transport import diffusion

    with h5py.File(path, "r") as fh:
        t = fh["particles/all/position/time"][()]
    traj = read_h5md(path, start=int(np.searchsorted(t, t[0] + skip_ps - 1e-9)))
    (name,) = traj.system.species
    d = diffusion(traj, t0, species=[name])[f"D_{name}_m2_per_s"]
    return {"D_m2_s": d["mean"], "block_se": d["sem"], **v1.t_com_check(path, t0, skip_ps)}


def arm(data: Path, plan: dict) -> dict:
    """D and viscosity of one arm; `complete` only if all three runs of D entered."""
    p = plan["protocol"]
    runs = {}
    for r in (1, 2, 3):
        path = data / f"runs/nvt/s{r}/out/trajectory.h5"
        if path.is_file():
            runs[f"s{r}"] = diffusion_run(path, p["T0_K"], p["nvt_skip_ps"])
    good = [v["D_m2_s"] for v in runs.values() if v["ok"]]
    out = {"nvt": runs, "complete": len(good) == 3}
    if len(good) >= 2:
        out["D_box_1e-9_m2_s"] = [1e9 * x for x in mean_se(good)]
    v1.SYSTEMS["dmc"] = {
        "runs": [f"s{r}{x}" for r in (1, 2, 3) for x in "ab"],
        "T_K": p["T0_K"],
        "skip_ps": p["gk_skip_ps"],
        "segment_ps": p["gk_segment_ps"],
        "eta_ref_mPa_s": 0.57,
        "ref": "nmr_uchida2021_diffusion_ec_dmc (neat DMC, 298 K)",
    }
    eta = v1.analyse_system("dmc", data / "runs/gk")
    out["viscosity"] = eta
    if "eta_mPa_s" in eta and "D_box_1e-9_m2_s" in out:
        d, se = out["D_box_1e-9_m2_s"]
        dd = 1e9 * eta["yeh_hummer_dD_m2_s"]
        rel = eta["eta_sd_mPa_s"] / eta["eta_mPa_s"]
        out["D_YH_1e-9_m2_s"] = [d + dd, math.hypot(se, dd * rel)]
    return out


def agrees(ours: tuple[float, float], theirs: tuple[float, float]) -> dict:
    n = (ours[0] - theirs[0]) / math.hypot(ours[1], theirs[1])
    return {"ours": list(ours), "outside": list(theirs), "combined_SE": n, "agrees": abs(n) <= N_SE}


def reading(a: dict, step2: dict | None) -> dict:
    """README section 4, by the letter."""
    out = {}
    if not a["complete"] or "D_YH_1e-9_m2_s" not in a:
        return {"verdict": "none: runs missing or left out"}
    if a["viscosity"]["lower_bound"]:
        return {"verdict": "none: the viscosity is only a lower bound"}
    out["D"] = agrees(a["D_YH_1e-9_m2_s"], OUTSIDE["D_YH_1e-9_m2_s"])
    eta = a["viscosity"]
    out["eta"] = agrees((eta["eta_mPa_s"], eta["eta_sd_mPa_s"]), OUTSIDE["eta_mPa_s"])
    if out["D"]["agrees"] and out["eta"]["agrees"]:
        out["verdict"] = "A: the program gives the outside dynamics of neat DMC; its error is the model's"
    elif not out["D"]["agrees"]:
        out["verdict"] = (
            "B: D differs; our program or package is suspect until explained (first at the outside density, README 4)"
        )
    else:
        out["verdict"] = "C: only the viscosity differs; the pressure tensor or its analysis is suspect"
    if step2:
        m = step2["species"]["dmc"]["models"]["m1"]
        h, r = m["dh_vap_md_kJ_mol"], m["rho_g_cm3"]
        out["dHvap"] = {
            "ours": h,
            "outside": OUTSIDE["dHvap_kJ_mol"],
            "within_1_kJ_mol": abs(h[0] - OUTSIDE["dHvap_kJ_mol"][0]) <= DHVAP_BAND,
        }
        out["density_reported_only"] = {"ours": r, "outside": OUTSIDE["rho_g_cm3"]}
    return out


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--data", type=Path, default=Path.home() / "ucmd-runs" / HERE.name / "m1")
    ap.add_argument("--step2", type=Path, help="result.json of studies/2026-12-31_cohesion-step2")
    ap.add_argument("--out", type=Path, default=HERE / "result/result.json")
    a = ap.parse_args()
    res = arm(a.data, tomllib.loads((HERE / "plan.toml").read_text()))
    res["reading"] = reading(res, json.loads(a.step2.read_text()) if a.step2 else None)
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(json.dumps(res, indent=1) + "\n")
    print(json.dumps(res["reading"], indent=1))
    return 0 if not res["reading"]["verdict"].startswith("none") else 1


if __name__ == "__main__":
    sys.exit(main())
