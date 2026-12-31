"""Criterion 4: V-1's running_eta against this study's own correlation and prefactor, same segment, same five components. Usage: compare_gk.py T_K TENSOR.npz"""

import sys

import numpy as np

from greenkubo import KB, acf
from synthetic import v1

T, z = float(sys.argv[1]), np.load(sys.argv[2])
p, dt, V = z["p"][:, 100000:200000], float(z["dt"]), float(z["volume"])
five = np.stack([p[3], p[4], p[5], (p[0] - p[1]) / 2, (p[1] - p[2]) / 2])
n = 20001
theirs = v1.running_eta(five, dt, V, T, n)
g = acf(five, n).mean(0)
mine = np.r_[0, np.cumsum((g[1:] + g[:-1]) / 2)] * dt * V * 1e-27 / (KB * T) * 1e10 * 1e-12 * 1e3
i = [round(t / dt) for t in (1, 5, 20, 60)]
print("V-1:", theirs[i].round(4), "own:", mine[i].round(4), "largest relative difference beyond 1 ps", f"{abs(mine[i[0] :] / theirs[i[0] :] - 1).max():.1e}")
