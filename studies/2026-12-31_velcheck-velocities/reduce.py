"""Reduce one trajectory to what motion.py needs. usage: reduce.py TRAJ.h5 SKIP_PS OUT.npz [STRIDE]

Molecule centres (unwrapped), carbonyl O of every solvent molecule and the C=O unit vector; Li and P
are their own or their molecule's centre. The carbonyl O is the O with one C neighbour within
0.16 nm in the first frame.
"""

import sys

import h5py
import numpy as np

from velo import System

path, skip, out = sys.argv[1], float(sys.argv[2]), sys.argv[3]
stride = int(sys.argv[4]) if len(sys.argv) > 4 else 1
with h5py.File(path) as h:
    s = System(h)
    p = h["particles/all"]
    t = p["position/time"][:]
    first = int(np.searchsorted(t, skip - 1e-6))
    x0 = p["position/value"][first].astype(float)
    solv = np.flatnonzero(np.isin(s.name, ["EC", "DMC", "EMC", "VC"]))
    co, cc = [], []
    for k in solv:
        a = np.arange(s.start[k], s.start[k] + s.nat[k])
        o, c = a[s.el[a] == "O"], a[s.el[a] == "C"]
        d = np.linalg.norm(x0[o][:, None] - x0[c][None], axis=-1)
        n = (d < 0.16).sum(1)
        j = np.flatnonzero(n == 1)
        assert len(j) == 1
        co.append(o[j[0]])
        cc.append(c[np.argmin(d[j[0]])])
    X, O, U, L = [], [], [], []
    for a in range(first, len(t), 300 * stride):
        x = p["position/value"][a : a + 300 * stride : stride].astype(float)
        X.append(s.com(x).astype("f4"))
        O.append(x[:, co].astype("f4"))
        u = x[:, co] - x[:, cc]
        U.append((u / np.linalg.norm(u, axis=-1, keepdims=True)).astype("f4"))
        L.append(p["box/edges/value"][a : a + 300 * stride : stride][:, [0, 1, 2], [0, 1, 2]])
np.savez(out, X=np.concatenate(X), O=np.concatenate(O), U=np.concatenate(U), L=np.concatenate(L),
         name=s.name.astype("U4"), solv=solv, dt=stride * (t[-1] - t[first]) / (len(t) - 1 - first))  # fmt: skip
print(out, len(t) - first, "frames")
