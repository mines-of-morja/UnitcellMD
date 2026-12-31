"""Frames (x, v, box) and the thermo row of the same step, into one npz. ucmd-analysis venv (h5py).

python extract_frames.py A1 OUT.npz gk/T25_s1a:0 gk/T25_s1a:900000 nvt/T25_s1:0 ...
"""

import json
import sys

import h5py
import numpy as np

a1, out = sys.argv[1:3]
d = {}
for a in sys.argv[3:]:
    run, step = a.split(":")
    with h5py.File(f"{a1}/runs/{run}/out/trajectory.h5", "r") as f:
        p = f["particles/all"]
        i = int(np.searchsorted(p["position/step"][:], int(step)))
        assert p["position/step"][i] == int(step) == p["velocity/step"][i]
        x, v, L = (
            p["position/value"][i],
            p["velocity/value"][i],
            p["box/edges/value"][i],
        )
    with open(f"{a1}/runs/{run}/out/thermo.tsv") as f:
        head = f.readline().lstrip("# ").split()
        row = next(r for r in f if r.split("\t", 1)[0] == step)
    k = f"{run}|{step}"
    d |= {
        k + "|x": x,
        k + "|v": v,
        k + "|L": L[0, 0],
        k + "|log": json.dumps(dict(zip(head, map(float, row.split())))),
    }
np.savez(out, **d)
