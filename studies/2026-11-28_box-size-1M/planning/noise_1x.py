"""V-2 planning (README, decisions 2, 3 and 5): D of the existing 1x runs against the fit window, beta(t), the per-run
spread, a molecule half-split, and D in 1 ns segments. Exploration, not a result.

    HDF5_USE_FILE_LOCKING=FALSE ucmd-analysis/.venv/bin/python studies/2026-11-28_box-size-1M/planning/noise_1x.py OUT.json

Runs: the three 1 fs baselines of the scan, the three M1 runs of T2 (older bridge) and SC-1's three 0.5 fs runs, all NPT
5 ns from packing. Window D: the first 1.5 ns skipped. Segments: 1-2, 2-3, 3-4, 4-5 ns, lags 0.1-0.5 ns.
"""

from __future__ import annotations

import importlib.util
import json
import math
import statistics as st
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
STUDIES = HERE.parents[1]
spec = importlib.util.spec_from_file_location("v2", HERE.parent / "analyze.py")
a = importlib.util.module_from_spec(spec)
spec.loader.exec_module(a)

GROUPS = {
    "scan": ("2026-11-24_parameter-sensitivity-1M", "base_s{}"),
    "t2": ("2026-11-21_trial-t2-ec-model-1M", "t2_m1_s{}"),
    "half": ("2026-11-25_timestep-1M-0p5fs", "base_s{}"),
}
WINDOWS = {"100_700": (100.0, 700.0), "200_1000": (200.0, 1000.0), "350_1750": (350.0, 1750.0)}


def blocks_d(com: np.ndarray, dt: float) -> float:
    """The trials' estimator: 5 blocks, a line over 10-50 % of a block's lags."""
    out = []
    for b in a.blocks(len(com), 5):
        lags = np.arange(b.stop - b.start) * dt
        out.append(a.fraction_slope(lags, a.self_msd(com[b]), a.FitWindow()) / 6.0 * a.c.NM2_PER_PS_IN_M2_PER_S)
    return st.fmean(out)


def one_run(path: Path) -> dict:
    d = a.barycentric_coms(path, 1500.0)
    dt = float(d["times_ps"][1] - d["times_ps"][0])
    lags = np.arange(len(d["times_ps"])) * dt
    rng = np.random.default_rng(1)
    res = {}
    for n in a.SPECIES:
        com = d["coms"][n]
        m = a.self_msd(com)
        r = {f"D_{k}": a.slope(lags, m, w) / 6.0 * a.c.NM2_PER_PS_IN_M2_PER_S for k, w in WINDOWS.items()}
        r["D_blocks"] = blocks_d(com, dt)
        r["beta"] = {f"{t:g}": a.beta(lags, m, (t, 2 * t)) for t in (50.0, 100.0, 200.0, 400.0, 800.0)}
        idx = rng.permutation(com.shape[1])
        h = len(idx) // 2
        r["D_half_split"] = [a.diffusion(com[:, part], dt, WINDOWS["200_1000"]) for part in (idx[:h], idx[h:])]
        res[n] = r
    seg = a.barycentric_coms(path, 1000.0)
    n_seg = len(seg["times_ps"]) // 4
    for n in a.SPECIES:
        res[n]["D_segments"] = [a.diffusion(seg["coms"][n][i * n_seg : (i + 1) * n_seg], dt, (100.0, 500.0))
                                for i in range(4)]  # fmt: skip
    return res


def main(out_path: str) -> None:
    runs = {}
    for g, (study, pattern) in GROUPS.items():
        for k in (1, 2, 3):
            runs[f"{g}_s{k}"] = one_run(STUDIES / study / "runs" / pattern.format(k) / "T20C/out/trajectory.h5")
            print(g, k, flush=True)
    summary = {}
    for n in a.SPECIES:
        row = {}
        for key in [f"D_{k}" for k in WINDOWS] + ["D_blocks"]:
            sds = [st.stdev(math.log(runs[f"{g}_s{k}"][n][key]) for k in (1, 2, 3)) for g in GROUPS]
            row[key] = {"mean_by_group": [st.fmean(runs[f"{g}_s{k}"][n][key] for k in (1, 2, 3)) for g in GROUPS],
                        "sd_ln_by_group": sds, "sd_ln_pooled": math.sqrt(sum(s * s for s in sds) / len(sds))}  # fmt: skip
        halves = [math.log(r[n]["D_half_split"][0] / r[n]["D_half_split"][1]) for r in runs.values()]
        row["half_split_sd_ln_full_sample"] = math.sqrt(sum(h * h for h in halves) / len(halves)) / 2.0
        seg = np.array([runs[r][n]["D_segments"] for r in runs])
        rel = seg / seg.mean(axis=1, keepdims=True)
        trend = np.polyfit(np.arange(4) + 1.5, rel.T, 1)[0]  # per ns, one per run
        row["segments_rel_mean"] = rel.mean(axis=0).tolist()
        row["trend_pct_per_ns"] = {"mean": 100 * float(trend.mean()),
                                   "se": 100 * float(trend.std(ddof=1) / math.sqrt(len(trend)))}  # fmt: skip
        row["beta_scan_s1"] = runs["scan_s1"][n]["beta"]
        summary[n] = row
        print(n, json.dumps({k: (round(v["sd_ln_pooled"], 3) if isinstance(v, dict) and "sd_ln_pooled" in v else v)
                             for k, v in row.items() if k != "beta_scan_s1"}))  # fmt: skip
    Path(out_path).write_text(json.dumps({"runs": runs, "summary": summary}, indent=1) + "\n")


if __name__ == "__main__":
    main(sys.argv[1])
