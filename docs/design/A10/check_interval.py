"""A10 §5 open point 1 (docs/design/A10-raman.md, section of 2026-12-24): the Li contact checked
in every frame (ucmd-analysis `raman_model`) or every 0.1 ps (G2's analyze.py: frames
block_start + k·50 at 2 fs), on synthetic contact series.

    ucmd-analysis/.venv/bin/python docs/design/A10/check_interval.py

Block: 10 ps = 5000 frames of 2 fs. "Reclassified" = mixed under the per-frame rule but bound
under the 0.1-ps rule; a free molecule with brief contacts gives the same numbers.

Analytic (mine): an excursion of d frames with a uniform start is seen by checks every s
frames with probability min(1, d/s). Excursions arriving as a Poisson process (λ per block)
with exponential durations of mean τ are seen at rate λ·p, p = (τ/s)(1 − e^{−s/τ}), so
P(reclassified) = e^{−λp} − e^{−λ}. λ and τ of the real electrolyte are not measured in the
project (the residence studies stored a frame every 2 ps); they are scanned here.
"""

from __future__ import annotations

import numpy as np
from ucmd_analysis.raman_model import block_membership

N, S, DT_FS = 5000, 50, 2.0  # frames per block, check stride (0.1 ps), frame interval


def single_excursion(rng: np.random.Generator, d: int, molecules: int = 20000) -> float:
    touch = np.ones((N, molecules), dtype=bool)
    for m, t0 in enumerate(rng.integers(0, N - d, size=molecules)):
        touch[t0 : t0 + d, m] = False
    every, g2 = block_membership(touch), block_membership(touch[::S])
    return float(np.mean((every == -1) & (g2 == 1)))


def poisson(rng: np.random.Generator, tau_fs: float, lam: float, molecules: int = 4000):
    touch = np.ones((N, molecules), dtype=bool)
    for m, k in enumerate(rng.poisson(lam, size=molecules)):
        for _ in range(k):
            t0 = rng.integers(0, N)
            touch[t0 : t0 + rng.geometric(DT_FS / tau_fs), m] = False
    every, g2 = block_membership(touch), block_membership(touch[::S])
    s_fs = S * DT_FS
    p = (tau_fs / s_fs) * (1.0 - np.exp(-s_fs / tau_fs))
    return (
        float(np.mean(every == -1)),
        float(np.mean((every == -1) & (g2 == 1))),
        float(np.exp(-lam * p) - np.exp(-lam)),
    )


def main() -> int:
    rng = np.random.default_rng(1)
    print(
        "A. one excursion of d frames in a bound block: share still bound at 0.1 ps (MC, analytic)"
    )
    for d in (1, 5, 10, 25, 49, 50):
        print(f"  {DT_FS * d:5.0f} fs: {single_excursion(rng, d):.3f}  {max(0.0, 1 - d / S):.3f}")
    print("B. Poisson excursions: tau_fs lambda | per-frame mixed | reclassified MC | analytic")
    for tau_fs in (10.0, 20.0, 50.0, 100.0):
        for lam in (0.1, 0.5, 1.0, 3.0):
            mixed, re, an = poisson(rng, tau_fs, lam)
            print(f"  {tau_fs:5.0f} {lam:4.1f} | {mixed:.3f} | {re:.3f} | {an:.3f}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
