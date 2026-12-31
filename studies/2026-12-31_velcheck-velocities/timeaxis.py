"""Time axis of a production run with coarse frames, from the exact relation (stationary liquid)

    MSD(c) - MSD(a) = 2 * integral_a^c g(tau) dtau,   g(tau) = <dX(tau) . (V(0) + V(tau))>/2

for the molecule centres. Left: positions only. Right: positions, stored velocities and the time of the
file. If the true time were f times the file's time, left/right = f. g is integrated with Simpson's rule
over the stored frames from lag 1 to lag 5 (9) frames; both sides in 10 blocks.
usage: timeaxis.py TRAJ.h5 SKIP_PS NLAG OUT.json     (NLAG even; lags 1 .. NLAG+1)
"""

import sys

import h5py
import numpy as np

from velo import System, config, dump

path, skip, nlag, out = sys.argv[1], float(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
NB = 10
with h5py.File(path) as h:
    s = System(h)
    p = h["particles/all"]
    t, step = p["velocity/time"][:], p["velocity/step"][:]
    cfg = config(h)
    first = int(np.searchsorted(t, skip - 1e-6))
    X, V = [], []
    for a in range(first, len(t), 400):
        X.append(s.com(p["position/value"][a : a + 400].astype(float)))
        V.append(s.com(p["velocity/value"][a : a + 400].astype(float)))
X, V = np.concatenate(X), np.concatenate(V)
hh = float((t[-1] - t[first]) / (len(t) - 1 - first))
groups = {n: s.name == n for n in s.species}
groups["solvent"] = np.isin(s.name, ["EC", "DMC", "EMC", "VC"])
lags = range(1, nlag + 2)
w = np.ones(nlag + 1)
w[1:-1:2], w[2:-1:2] = 4, 2
edges = np.linspace(0, len(X), NB + 1).astype(int)
res = {}
msd, g = np.zeros((NB, len(lags), len(s.M))), np.zeros((NB, len(lags), len(s.M)))
for b in range(NB):
    x, v = X[edges[b] : edges[b + 1]], V[edges[b] : edges[b + 1]]
    for k, j in enumerate(lags):
        d = x[j:] - x[:-j]
        msd[b, k] = (d**2).sum(-1).mean(0)
        g[b, k] = 0.5 * (d * (v[j:] + v[:-j])).sum(-1).mean(0)
for n, sel in groups.items():
    left = (msd[:, -1] - msd[:, 0])[:, sel].mean(1)
    right = 2 * hh / 3 * np.einsum("k,bk->b", w, g[:, :, sel].mean(-1))
    res[n] = {"left_nm2": left.tolist(), "right_nm2": right.tolist(),
              "msd_nm2": msd[:, :, sel].mean((0, 2)).tolist(), "g_nm2_per_ps": g[:, :, sel].mean((0, 2)).tolist()}  # fmt: skip
dump(out, {"frame_ps": hh, "lags_ps": [j * hh for j in lags], "frames": len(X), "groups": res,
           "steps_toml": cfg["run"]["steps"], "last_step": int(step[-1]), "last_time_ps": float(t[-1]),
           "time_minus_step_dt_max_ps": float(np.abs(t - step * cfg["run"]["timestep_fs"] * 1e-3).max())})  # fmt: skip
r = res["solvent"]
print(out, "solvent left/right", np.sum(r["left_nm2"]) / np.sum(r["right_nm2"]), "Li", np.sum(res["Li"]["left_nm2"]) / np.sum(res["Li"]["right_nm2"]))  # fmt: skip
