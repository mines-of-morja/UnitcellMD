"""Do the stored velocities and the time axis match the motion? Dense run (x and v every 2 fs).

usage: dense.py TRAJ.h5 T0_K OUT.json
Segments of 0.8 ps are read at 10 places. Three tests:
 slope   centres: displacement over t against the Simpson integral of the stored V dt (time from the
         file); slope = sum(dX.I)/sum(I.I). Atoms per element the same way.
 msd     centres, positions only: MSD(t)/((3 kT0/M)(1-M/Mtot) t^2), and its limit t -> 0 from a
         fit a + b t^2 + c t^4. Needs x, the time axis, T0 and M; no velocity.
 accel   centres: M^2 <A^2> with A = dV/dt from the stored velocities (compared in combine.py with the
         stored forces of the A1 dthalf runs, a scale test of force = mass * acceleration)
"""

import sys

import h5py
import numpy as np

from velo import KB, System, dump

LEN, NSEG = 401, 10
LAGS = [1, 2, 3, 4, 5, 6, 8, 10, 12, 15, 20, 30, 40, 50]  # frames, for the MSD
WINDOWS = [2, 10, 50, 200, 400]  # frames, for the slope


def simpson(v, n, dt):
    """Integral over n frames (even), starting at every n-th frame."""
    w = np.ones(n + 1)
    w[1:-1:2], w[2:-1:2] = 4, 2
    st = np.arange(0, v.shape[0] - n, n)
    return st, sum(w[k] * v[st + k] for k in range(n + 1)) * dt / 3


def main(path, t0, out):
    with h5py.File(path) as h:
        s = System(h)
        p = h["particles/all"]
        t, step = p["velocity/time"][:], p["velocity/step"][:]
        assert np.array_equal(t, p["position/time"][:])
        starts = np.linspace(np.searchsorted(t, 10), len(t) - LEN - 1, NSEG).astype(int)
        msd = {n: [] for n in s.species}
        slope = {k: {n: [] for n in s.species} for k in WINDOWS}
        els = sorted({str(e) for e in s.el})
        eslope = {e: [] for e in els}
        acc = {n: [] for n in s.species}
        for a in starts:
            x = p["position/value"][a : a + LEN].astype(float)
            v = p["velocity/value"][a : a + LEN].astype(float)
            dt = (t[a + LEN - 1] - t[a]) / (LEN - 1)
            X, V = s.com(x), s.com(v)
            for k in WINDOWS:
                st, i = simpson(V, k, dt)
                d = X[st + k] - X[st]
                for n in s.species:
                    w = s.name == n
                    slope[k][n].append([(d[:, w] * i[:, w]).sum(), (i[:, w] ** 2).sum()])
            st, i = simpson(v, 50, dt)
            d = x[st + 50] - x[st]
            for e in els:
                w = s.el == e
                eslope[e].append([(d[:, w] * i[:, w]).sum(), (i[:, w] ** 2).sum()])
            A = (V[2:] - V[:-2]) / (2 * dt)
            for n in s.species:
                w = s.name == n
                v2 = 3 * KB * t0 * s.f_com[w][0] / s.M[w][0]
                acc[n].append(float((s.M[w][0] * (A[:, w] ** 2).sum(-1)).mean()))
                msd[n].append([float(((X[j:, w] - X[:-j, w]) ** 2).sum(-1).mean() / (v2 * (j * dt) ** 2)) for j in LAGS])  # fmt: skip
        dstep = np.diff(step)

    def ratio(a):
        """Pooled slope and its error from the spread over the segments (jackknife)."""
        a = np.array(a)
        full = a[:, 0].sum() / a[:, 1].sum()
        jk = np.array([(a[:, 0].sum() - r[0]) / (a[:, 1].sum() - r[1]) for r in a])
        return [float(full), float(np.sqrt((len(a) - 1) / len(a) * ((jk - jk.mean()) ** 2).sum()))]

    res = {
        "T0_K": t0, "lag_ps": [j * 0.002 for j in LAGS], "segments": len(starts),
        "time_over_step_ps": [float((t[1:] / step[1:]).min()), float((t[1:] / step[1:]).max())],
        "step_between_frames": [int(dstep.min()), int(dstep.max())],
        "slope_centres": {f"{k * 2} fs": {n: ratio(a) for n, a in d.items()} for k, d in slope.items()},
        "slope_atoms_100fs": {e: ratio(a) for e, a in eslope.items()},
        "msd_ratio": {n: np.mean(a, 0).tolist() for n, a in msd.items()}, "msd_limit": {},
        "M_A2_kjmol2_per_nm2_amu": {n: [float(np.mean(a)), float(np.std(a, ddof=1) / len(a) ** 0.5)] for n, a in acc.items()},
    }  # fmt: skip
    tt = np.array(LAGS[:10]) * 0.002
    for n, a in msd.items():
        fit = [np.polyfit(tt**2, np.array(r)[:10], 2)[2] for r in a]
        res["msd_limit"][n] = [float(np.mean(fit)), float(np.std(fit, ddof=1) / len(fit) ** 0.5)]
    dump(out, res)
    print(res)


main(sys.argv[1], float(sys.argv[2]), sys.argv[3])
