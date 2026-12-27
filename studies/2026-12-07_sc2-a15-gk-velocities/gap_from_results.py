"""README section 10, part B: how much of C2's Green–Kubo/Einstein gap the window kernel explains, from the committed
running integrals alone (no trajectory needed).

    ucmd-analysis/.venv/bin/python ../UnitcellMD-wtsc2/studies/2026-12-07_sc2-a15-gk-velocities/gap_from_results.py

The Einstein value of a window is a least-squares slope of the MSD, a parabola-weighted mean of its increments
(`analyze.lsq_weights`); the Green–Kubo value is an unweighted mean of the running integral. Both are linear, so the
kernel term of the block mean is the kernel applied to the block-mean running integral, which the result files hold
on every fifth lag (50 fs for the 1 ns run, 25 fs for the 205 ps segments). The coarser grid is checked by the
uniform mean it gives against C2's Green–Kubo value. Units of L: 10³⁶ (J m s)⁻¹.
"""

from __future__ import annotations

import importlib.util
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
UNIT = 1e36


def _lsq_weights():
    spec = importlib.util.spec_from_file_location("sc2_analyze", HERE / "analyze.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod.lsq_weights


def kernel_split(lag_ps: list[float], running: list[float], plateau_ps: tuple[float, float]) -> dict:
    """On the lags given: the unweighted window mean of the running integral, its least-squares-kernel mean, and
    their difference (`kernel`, Einstein's weighting minus Green–Kubo's)."""
    lags, run = np.asarray(lag_ps), np.asarray(running)
    inside = np.flatnonzero((lags >= plateau_ps[0] - 1e-9) & (lags <= plateau_ps[1] + 1e-9))
    y = run[inside[0] : inside[-1] + 1]
    uniform = float(y.mean())
    weighted = float(_lsq_weights()(len(y)) @ (0.5 * (y[1:] + y[:-1])))
    return {"uniform": uniform, "kernel_weighted": weighted, "kernel": weighted - uniform}


def rows(path: Path, segment: str | None) -> list[dict]:
    doc = json.loads(path.read_text())
    seg = doc if segment is None else doc["segments"][segment]
    ons = seg["onsager"]
    out = []
    for name in ("L_pp", "L_mm", "L_pm"):
        split = kernel_split(seg["running"][name]["lag_ps"], seg["running"][name]["mean"], (5.0, 10.0))
        diff = ons["difference"][name]
        total = -diff["mean"]  # Einstein − Green–Kubo
        out.append({
            "segment": segment or "nvt-long",
            "coefficient": name,
            "einstein_minus_gk": total / UNIT,
            "sem": diff["sem"] / UNIT,
            "kernel": split["kernel"] / UNIT,
            "rest": (total - split["kernel"]) / UNIT,
            "grid_check_uniform_minus_gk": (split["uniform"] - ons["green_kubo"][name]["mean"]) / UNIT,
        })  # fmt: skip
    return out


def main() -> int:
    table = rows(HERE / "result" / "sc2_a15_long.json", None)
    for seg in ("nvt", "nve"):
        table += rows(HERE / "result" / "sc2_a15.json", seg)
    print("segment   coeff  Ein−GK ± SEM     kernel   rest    (grid check)")
    for r in table:
        print(f"{r['segment']:9s} {r['coefficient']:5s} {r['einstein_minus_gk']:+6.2f} ± {r['sem']:4.2f}   "
              f"{r['kernel']:+6.2f}  {r['rest']:+6.2f}   ({r['grid_check_uniform_minus_gk']:+.2f})")  # fmt: skip
    return 0


if __name__ == "__main__":
    sys.exit(main())
