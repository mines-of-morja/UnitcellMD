"""Kinetic temperatures and velocity distributions of one run, from its stored velocities.

usage: speeds.py TRAJ.h5 T0_K SKIP_PS MAX_FRAMES OUT.json
Per molecule kind: temperature of the centres (corrected for the fixed total momentum), of the
rotation and of the internal motion; per element: temperature of the atoms. Each in 10 blocks.
Distribution of the centre velocities, scaled with the EXPECTED width sqrt(kT0(1-M/Mtot)/M):
counts in 40 bins of equal expected probability for the components (Gaussian) and for V^2 (chi^2_3).
"""

import sys

import h5py
import numpy as np

from velo import BAR, KB, System, config, dump, split

NB, BINS = 10, 40


def quantiles():
    """Edges of BINS equal-probability bins: normal and chi^2 with 3 degrees of freedom."""
    z = np.linspace(-8, 8, 400001)
    g = np.exp(-(z**2) / 2)
    c = np.cumsum(g)
    q = np.arange(1, BINS) / BINS
    e1 = np.interp(q, c / c[-1], z + (z[1] - z[0]) / 2)
    r = np.linspace(0, 9, 400001)
    c = np.cumsum(r**2 * np.exp(-(r**2) / 2))
    e3 = np.interp(q, c / c[-1], r + (r[1] - r[0]) / 2) ** 2
    return e1, e3


def main(path, t0, skip, nmax, out):
    e1, e3 = quantiles()
    with h5py.File(path) as h:
        s = System(h)
        p = h["particles/all"]
        tx, tv = p["position/time"][:], p["velocity/time"][:]
        assert np.array_equal(tx, tv) and np.array_equal(
            p["position/step"][:], p["velocity/step"][:]
        )
        first = int(np.searchsorted(tv, skip - 1e-6))
        stride = max(1, (len(tv) - first) // nmax)
        idx = np.arange(first, len(tv), stride)
        idx = idx[: len(idx) // NB * NB]
        cfg = config(h)
        box = p["box/edges/value"][:].astype(float)
        vol = np.abs(np.linalg.det(box if box.ndim == 3 else box[:, None, :] * np.eye(3)))[idx]
        obs = "observables/temperature/value"
        tlog = h[obs][:][idx] if obs in h else np.full(len(idx), np.nan)
        els = sorted({str(e) for e in s.el})
        T = {"centre": {n: [] for n in s.species}, "rotation": {}, "internal": {}, "element": {e: [] for e in els}}  # fmt: skip
        poly = [n for n in s.species if s.nat[s.name == n][0] > 2]
        T["rotation"], T["internal"] = {n: [] for n in poly}, {n: [] for n in poly}
        tot, kinp, axis = [], [], {n: np.zeros(3) for n in s.species}
        h1 = {n: np.zeros(BINS) for n in s.species}
        h3 = {n: np.zeros(BINS) for n in s.species}
        mom = {n: np.zeros(3) for n in s.species}  # count, sum z^2, sum z^4
        for k in range(0, len(idx), 50):
            sel = slice(idx[k], idx[min(k + 50, len(idx)) - 1] + 1, stride)
            x = p["position/value"][sel].astype(float)
            v = p["velocity/value"][sel].astype(float)
            V, _, cen, rot, inn = split(s, x, v)
            mv2 = s.m[None] * (v**2).sum(-1)
            tot.append(mv2.sum(1) / ((3 * len(s.m) - 3) * KB))
            kinp.append(cen.sum(1) / 3 / vol[k : k + 50] * BAR)
            for n in s.species:
                w = s.name == n
                fc = s.f_com[w][0]
                T["centre"][n].append(cen[:, w].mean(1) / (3 * KB * fc))
                z = V[:, w] / np.sqrt(KB * t0 * fc / s.M[w][0])
                axis[n] += (z**2).sum((0, 1))
                mom[n] += [z.size, (z**2).sum(), (z**4).sum()]
                h1[n] += np.bincount(np.searchsorted(e1, z.ravel()), minlength=BINS)
                h3[n] += np.bincount(np.searchsorted(e3, (z**2).sum(-1).ravel()), minlength=BINS)
                if n in poly:
                    T["rotation"][n].append(rot[:, w].mean(1) / (3 * KB))
                    T["internal"][n].append(inn[:, w].mean(1) / ((3 * s.nat[w][0] - 6) * KB))
            for e in els:
                w = s.el == e
                T["element"][e].append(mv2[:, w].mean(1) / (3 * KB))
        mass = {e: float(s.file_mass[s.el == e][0]) for e in els}

    def blocks(a):
        return np.concatenate(a).reshape(NB, -1).mean(1).tolist()

    dt = np.diff(tv)
    res = {
        "T0_K": t0, "T_set_K": cfg.get("thermostat", {}).get("temperature_K"),
        "integrator": cfg["run"]["integrator"], "timestep_fs": cfg["run"]["timestep_fs"],
        "steps": cfg["run"]["steps"], "last_time_ps": float(tv[-1]), "atoms": len(s.m),
        "molecules": len(s.M), "volume_nm3": float(vol.mean()), "frames": len(idx),
        "frame_ps": float(dt.mean()), "frame_ps_spread": float(np.ptp(dt)),
        "count": {n: int((s.name == n).sum()) for n in s.species},
        "natom": {e: int((s.el == e).sum()) for e in els}, "file_mass": mass,
        "T_all_K": blocks(tot), "T_log_K": float(tlog.mean()),
        "T_all_minus_log_max_K": float(np.abs(np.concatenate(tot) - tlog).max()),
        "kinetic_pressure_bar": blocks(kinp),
        "ideal_pressure_bar": float(((len(s.M) - 1) * KB * t0 / vol).mean() * BAR),
        "T_K": {k: {n: blocks(a) for n, a in d.items()} for k, d in T.items()},
        "axis_z2": {n: (a / (mom[n][0] / 3)).tolist() for n, a in axis.items()},
        "moments": {n: a.tolist() for n, a in mom.items()},
        "hist_component": {n: a.astype(int).tolist() for n, a in h1.items()},
        "hist_speed2": {n: a.astype(int).tolist() for n, a in h3.items()},
    }  # fmt: skip
    dump(out, res)
    print(out, len(idx), "frames", {n: round(float(np.mean(a)), 2) for n, a in res["T_K"]["centre"].items()})  # fmt: skip


if __name__ == "__main__":
    main(sys.argv[1], float(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4]), sys.argv[5])
