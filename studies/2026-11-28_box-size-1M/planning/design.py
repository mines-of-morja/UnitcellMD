"""V-2 planning (README, decisions 1 and 2, cost table): relative error of the Yeh-Hummer slope S and GPU cost of a
box-size design. Exploration, standard library only.

    python3 studies/2026-11-28_box-size-1M/planning/design.py

Noise: per-run SD of ln D at 1x for 3.5 ns analysed (docs/research/finite-size/v2_planning_noise.json, lags 0.2-1 ns,
pooled), scaled by sqrt(3.5 ns / t) and, in the planning model, by 1/sqrt(N/N1); the pessimistic model keeps the 1x
noise at every size. D at 1x: the 0.35-1.75 ns lag values of the scan's baselines (same file), rounded.
Throughput (steps/s, 1 fs, HIP mixed): 1250 at 7036 atoms (scan base_s3 1229, T2 1616-1635), 850 at 2x (SC-4's 13392
atoms ran 886), 2x and 8x at 12-13 million atom-steps/s (10000 atoms: 1260 steps/s; 13392: 886).
"""

from __future__ import annotations

import json
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
NOISE = json.loads((ROOT / "docs/research/finite-size/v2_planning_noise.json").read_text())["summary"]
KB, T, XI = 1.380649e-23, 293.15, 2.837297  # CODATA 2018 (exact), K, Yeh-Hummer 2004
L1 = 4.2825  # nm, the 1x box (T2, scan)
SIGMA_35NS = {n: NOISE[n]["D_200_1000"]["sd_ln_pooled"] for n in NOISE}
D1 = {n: NOISE[n]["D_350_1750"]["mean_by_group"][0] for n in NOISE}  # scan group, 1 fs
RATE = {1: 1250.0, 2: 850.0, 4: 450.0, 8: 225.0}


def slope_for(eta_pa_s: float) -> float:
    return XI * KB * T / (6 * math.pi * eta_pa_s) / 1e-9  # m2/s nm


def design(sizes: dict[int, int], prod_ns: float, npt_ns: float, eta: float, n_scaling: bool) -> dict:
    s = slope_for(eta)
    x = {k: 1.0 / (L1 * k ** (1 / 3)) for k in sizes}
    info, per = 0.0, {}
    for n, d1 in D1.items():
        a_inf = d1 + s / L1
        w, xs = [], []
        for k, seeds in sizes.items():
            sig = SIGMA_35NS[n] * math.sqrt(3.5 / prod_ns) * (1 / math.sqrt(k) if n_scaling else 1.0)
            w.append(seeds / (sig * (a_inf - s * x[k])) ** 2)
            xs.append(x[k])
        xm = sum(a * b for a, b in zip(w, xs)) / sum(w)
        i_n = sum(a * (b - xm) ** 2 for a, b in zip(w, xs))
        per[n] = 1 / math.sqrt(i_n) / s
        info += i_n
    hours = sum(seeds * (prod_ns + npt_ns) * 1e6 / RATE[k] / 3600 for k, seeds in sizes.items())
    return {"joint": 1 / math.sqrt(info) / s, "best_single": min(per.values()), "gpu_h": hours}


def main() -> None:
    print("D1 (1e-11 m2/s):", {n: round(v * 1e11, 2) for n, v in D1.items()}, " sigma(3.5 ns):",
          {n: round(v, 3) for n, v in SIGMA_35NS.items()})  # fmt: skip
    for sizes in ({1: 3, 2: 3, 4: 3}, {1: 3, 2: 2, 8: 2}, {1: 4, 8: 2}):
        for eta in (3.2e-3, 5e-3, 10e-3):
            a, b = (design(sizes, 10.0, 3.0, eta, ns) for ns in (True, False))
            print(f"{sizes} eta {eta * 1e3:4.1f} mPa s: rel SE(S) {a['joint']:.2f}-{a['best_single']:.2f} "
                  f"(pessimistic {b['joint']:.2f}-{b['best_single']:.2f}); GPU {a['gpu_h']:.1f} h")  # fmt: skip


if __name__ == "__main__":
    main()
