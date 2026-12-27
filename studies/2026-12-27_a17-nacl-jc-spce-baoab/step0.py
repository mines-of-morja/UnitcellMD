"""Step 0 of A1.7 target 2 (README §4; planned, not approved): the temperature checks before any target run.

    HDF5_USE_FILE_LOCKING=FALSE ../../ucmd-analysis/.venv/bin/python -I step0.py gate
        criteria 1-3 of README §4.1 from runs/step0 (GPU) and runs/step0_cpu -> result/step0.json; exit 0 only on a pass
    HDF5_USE_FILE_LOCKING=FALSE ../../ucmd-analysis/.venv/bin/python -I step0.py nhc
        the reading of README §4.3 from runs/step0_nhc (reported, never a gate) -> result/step0_nhc.json

Temperatures per frame from rigid.py (stored positions, velocities and forces).
"""

from __future__ import annotations

import json
import math
import sys
import tomllib
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import rigid

T0_K = 298.15
SKIP_GPU_PS = 100.0  # fresh velocities at t = 0 (as V-3)
SKIP_CPU_PS = 2.0  # the CPU runs start from the pilot's last frame with its velocities
CANCELLED_T_ON_K = 280.6  # nacl_m3_w4000, 17.6-35.3 ns (studies/2026-11-27_a17-nacl-jc-spce/README.md, "On hold")
NHC_TOLERANCE = 0.1  # of T_c/2: the discrete RATTLE multiplier against the exact constraint force (README §4.3)


def mean_se(values) -> tuple[float, float]:
    v = np.asarray(values, dtype=float)
    return float(v.mean()), rigid.block_se(v)


def criteria(gpu: dict, cpu: dict) -> dict:
    """README §4.1. 1: T_com within 0.5 K or 2 SE of T0 (ADR 0020 item 2). 2: T_on - (T0 - ΔT_half) within 2 SE of the
    per-frame difference. 3: the CPU engine's T_on and T_com equal the GPU's within 2 combined SE. Tolerances 2 and 3
    are proposed (design §9.4); the author sets them."""
    out: dict = {}
    t_com, se_com = mean_se(gpu["T_com_K"])
    out["1_T_com"] = {"T_com_K": t_com, "se": se_com, "difference": t_com - T0_K,
                      "pass": rigid.within(t_com - T0_K, se_com)}  # fmt: skip
    d, se_d = mean_se(np.asarray(gpu["T_on_K"]) - (T0_K - np.asarray(gpu["dT_half_K"])))
    out["2_on_step"] = {"T_on_K": float(np.mean(gpu["T_on_K"])), "dT_half_K": float(np.mean(gpu["dT_half_K"])),
                        "difference": d, "se": se_d, "pass": abs(d) <= 2.0 * se_d}  # fmt: skip
    for key in ("T_on_K", "T_com_K"):
        g, se_g = mean_se(gpu[key])
        c, se_c = mean_se(cpu[key])
        bound = 2.0 * math.hypot(se_g, se_c)
        out[f"3_cpu_{key[:-2]}"] = {"gpu": g, "cpu": c, "difference": c - g, "bound": bound,
                                    "pass": abs(c - g) <= bound}  # fmt: skip
    reported = {
        "dT_half_raw_K": float(np.mean(gpu["dT_half_raw_K"])),  # what dthalf.py would give (no projection)
        "half_T_c_K": mean_se(gpu["half_T_c_K"]),  # README §4.3: the prediction for the cancelled run
    }
    return {"criteria": out, "passed": all(c["pass"] for c in out.values()), "reported": reported}


def nhc_reading(nhc: dict) -> dict:
    """README §4.3 (proposed, reported only): under the Nosé–Hoover chain of the engine's order, T_on = T0 - T_c/2, with
    T_c/2 from the same run's frames. Consistent if within 0.5 K, 2 combined SE or 10 % of T_c/2."""
    t_on, se_on = mean_se(nhc["T_on_K"])
    half, se_half = mean_se(nhc["half_T_c_K"])
    predicted = T0_K - half
    diff = t_on - predicted
    tol = max(0.5, 2.0 * math.hypot(se_on, se_half), NHC_TOLERANCE * half)
    deficit = round(T0_K - CANCELLED_T_ON_K, 2)
    return {
        "T_on_K": t_on, "se": se_on, "half_T_c_K": half, "half_T_c_se": se_half, "predicted_T_on_K": predicted,
        "difference": diff, "tolerance": tol, "T_com_K": mean_se(nhc["T_com_K"]),
        "reading": "consistent with the hypothesis" if abs(diff) <= tol else "not consistent with the hypothesis",
        "cancelled_run": {"deficit_K": deficit, "half_T_c_K": half, "difference": deficit - half,
                          "note": "4000-water box, bridge c2cc427 (same NHC and RATTLE code as main), "
                                  "Nosé–Hoover tau 1 ps; its SE is not recorded"},
    }  # fmt: skip


def stats(name: str, skip_ps: float) -> dict:
    run = HERE / "runs" / name
    dt_ps = tomllib.loads((run / "run.toml").read_text())["run"]["timestep_fs"] / 1000.0  # the run's own step
    return rigid.trajectory_stats(str(run / "out" / "trajectory.h5"), dt_ps, skip_ps)


def dump(path: Path, doc: dict) -> None:
    path.parent.mkdir(exist_ok=True)
    path.write_text(json.dumps(doc, indent=1, default=float) + "\n")


def main(argv: list[str]) -> int:
    match argv:
        case ["gate"]:
            out = criteria(stats("step0", SKIP_GPU_PS), stats("step0_cpu", SKIP_CPU_PS))
            dump(HERE / "result" / "step0.json", out)
            print(json.dumps({k: v["pass"] for k, v in out["criteria"].items()}, indent=1))
            return 0 if out["passed"] else 1
        case ["nhc"]:
            out = nhc_reading(stats("step0_nhc", SKIP_CPU_PS))
            dump(HERE / "result" / "step0_nhc.json", out)
            print(out["reading"])
            return 0
    print(__doc__, file=sys.stderr)
    return 2


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
