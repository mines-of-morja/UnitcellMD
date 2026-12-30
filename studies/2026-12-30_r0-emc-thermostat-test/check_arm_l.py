"""The same split on arm L's finished Nosé–Hoover trajectory (README §3): python check_arm_l.py TRAJECTORY.h5 [SKIP_PS]"""

import sys

import h5py
import numpy as np

from motion import block_mean, temperatures

with h5py.File(sys.argv[1], "r") as f:
    g = f["particles/all"]
    m, mol, t = g["mass"][()], g["molecule_index"][()].astype(int), g["velocity/time"][()]
    keep = np.flatnonzero(t >= (float(sys.argv[2]) if len(sys.argv) > 2 else 10000.0))[::5]
    r = [temperatures(g["position/value"][k].astype(float), g["velocity/value"][k].astype(float), m, mol, True) for k in keep]
for key in r[0]:
    print(f"{key:12s} %.2f ± %.2f" % block_mean(np.array([q[key] for q in r])), f"({len(r)} frames)")
