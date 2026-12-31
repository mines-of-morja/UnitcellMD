"""Thermo table with pressure-tensor columns -> OUT.npz (t in ps, p = xx yy zz xy xz yz in bar, volume). Usage: tensor_npz.py THERMO OUT"""

import sys

import numpy as np

src, out = sys.argv[1:3]
with open(src) as fh:
    names = fh.readline().lstrip("# ").strip().split("\t")
cols = ["time_ps", "volume_nm3"] + [f"pressure_{c}_bar" for c in ("xx", "yy", "zz", "xy", "xz", "yz")]
a = np.loadtxt(src, usecols=[names.index(c) for c in cols])
gap = np.diff(a[:, 0])
assert abs(gap - gap[0]).max() < 2e-6 and np.isfinite(a).all(), "uneven or not finite"
np.savez(out, t=a[:, 0], p=a[:, 2:].T, volume=a[:, 1].mean(), dt=(a[-1, 0] - a[0, 0]) / (len(a) - 1))
print(src.split("/runs/")[-1], a.shape, "dt", gap[0], "V", a[:, 1].mean(), "+-", np.ptp(a[:, 1]), "mean p", a[:, 2:].mean(0).round(1))
