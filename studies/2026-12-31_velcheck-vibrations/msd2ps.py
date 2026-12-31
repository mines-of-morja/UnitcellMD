"""Cage check and clock of the production runs: mean-square displacement of the molecular centres in 2 ps.

    msd2ps.py OUT.json DENSE.h5 A1_NVT_DIR

The production runs store a frame every 2 ps (label). In the dense run 2 ps are 1000 frames of 2 fs, whose clock replay.py has checked to
2e-5. The same liquid (1 M, 25 C) must give the same displacement; a wrong frame label of the production runs would show here.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import h5py
import numpy as np

from equip import molecules

ELEMENT = [(2, "H"), (8, "Li"), (13, "C"), (17, "O"), (20, "F"), (99, "P")]


def centres(g, frames, mol, m):
    size = {"Li": 1, "PF6": 7, "EC": 10, "DMC": 12, "EMC": 15, "VC": 8}
    out: dict[str, list] = {k: [] for k in mol}
    for f in frames:
        x = g["position/value"][int(f)].astype(float)
        for k, s in mol.items():
            idx = s[:, None] + np.arange(size[k])
            out[k].append((m[idx[0]][:, None] * x[idx]).sum(1) / m[idx[0]].sum())
    return {k: np.array(v) for k, v in out.items()}


def run(path, lag, starts):
    with h5py.File(path) as h:
        g = h["particles/all"]
        m = g["mass"][:]
        el = np.array([next(e for lim, e in ELEMENT if q < lim) for q in m])
        mol = molecules(g, el)
        a, b = centres(g, starts, mol, m), centres(g, starts + lag, mol, m)
        label = float(g["position/time"][int(starts[0] + lag)] - g["position/time"][int(starts[0])])
    r = {}
    for k in a:
        q = ((b[k] - a[k]) ** 2).sum(-1).mean(1)
        r[k] = [float(q.mean() * 100), float(q.std(ddof=1) / len(q) ** 0.5 * 100)]  # A^2
    return label, r


def main() -> int:
    out, dense, a1 = sys.argv[1:4]
    label, r = run(dense, 1000, np.arange(5000, 29001, 1000))
    res = {"dense_25C": {"label_ps": label, "msd_A2": r}}
    for t in ("Tm20", "Tm5", "T10", "T25", "T45"):
        rr = [run(f"{a1}/{t}_s{s}/out/trajectory.h5", 1, np.arange(1000, 15000, 350)) for s in (1, 2, 3)]
        res[t] = {
            "label_ps": rr[0][0],
            "msd_A2": {
                k: [float(np.mean([q[1][k][0] for q in rr])), float(np.sqrt(sum(q[1][k][1] ** 2 for q in rr)) / 3)] for k in rr[0][1]
            },
        }
    for k, v in res.items():
        print(k, v["label_ps"], {s: f"{q[0]:.4f}({q[1]:.4f})" for s, q in v["msd_A2"].items()})
    Path(out).write_text(json.dumps(res, indent=0))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
