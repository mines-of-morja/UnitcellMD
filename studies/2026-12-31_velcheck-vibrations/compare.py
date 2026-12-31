"""B against C: band positions (one factor on the time axis) and kinetic energy per mode and per frequency range.

    compare.py local OUT.json          (reads c_SPECIES.npz from spectrum.py)

Expected position: nu~ = (2/dt) asin(w dt/2)/(2 pi c), dt = 1 fs. Expected kinetic temperature of a mode on step:
T* s sqrt(1 - s^2)/asin(s), s = w dt/2, T* = 298.15 K. Errors: spread over the 12 (modes) or 6 (ranges) time segments.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

C = 0.0299792458  # cm/ps
DT = 0.001
T_STAR = 298.15
SPECIES = ("EC", "DMC", "EMC", "VC", "PF6")
NU_MIN = 300.0


def half(nu):
    return np.pi * C * np.asarray(nu, float) * DT


def shifted(nu):
    return 2 / DT * np.arcsin(half(nu)) / (2 * np.pi * C)


def t_on(nu):
    s = np.maximum(half(nu), 1e-9)
    return s * np.sqrt(1 - s * s) / np.arcsin(s)


def peak(nu, p, centre, width):
    """Vertex of the parabola through the highest bin within centre +- width."""
    k = np.flatnonzero(np.abs(nu - centre) < width)
    i = k[p[k].argmax()]
    den = p[i - 1] - 2 * p[i] + p[i + 1]
    return nu[i] + (0.5 * (p[i - 1] - p[i + 1]) / den if den else 0.0) * (nu[1] - nu[0])


def mean_se(x, axis=0):
    x = np.asarray(x, float)
    return x.mean(axis), x.std(axis, ddof=1) / np.sqrt(x.shape[axis])


def main() -> int:
    d, out = sys.argv[1:3]
    res: dict = {"modes": {}, "ranges": {}}
    all_r, all_nu, all_sp = [], [], []
    for sp in SPECIES:
        z = np.load(f"{d}/c_{sp}.npz")
        nb, spec, nu = z["nu_b"], z["mode"], z["mode_nu"]  # spec (segments, bins, modes)
        rows = []
        for k in range(6, len(nb)):
            want = float(shifted(nb[k]))
            t, se = mean_se(spec[:, :, k].sum(1))
            # position: jackknife over the segments of the mean spectrum
            jack = [peak(nu, np.delete(spec, j, 0).mean(0)[:, k], want, 60) for j in range(len(spec))]
            pos = peak(nu, spec.mean(0)[:, k], want, 60)
            sep = np.sqrt((len(jack) - 1) * np.var(jack))
            rows.append([float(nb[k]), want, float(pos), float(sep), float(t), float(se), float(T_STAR * t_on(nb[k]))])
        res["modes"][sp] = rows
        r = np.array(rows)
        s = r[:, 0] > NU_MIN
        all_r += list(r[s, 2] / r[s, 1])
        all_nu += list(r[s, 0])
        all_sp += [sp] * int(s.sum())
    a, nu, who = np.array(all_r), np.array(all_nu), np.array(all_sp)
    # the error counts molecules (5 clusters), not modes: modes of one molecule share the same environment
    per = {sp: float(np.log(a[who == sp]).mean()) for sp in SPECIES}
    m, se = mean_se(list(per.values()))
    res["factor"] = {"all_modes_mean": float(np.exp(np.log(a).mean())), "median": float(np.median(a)), "sd_of_a_mode": float(np.log(a).std(ddof=1)),
                     "se_modes": float(np.log(a).std(ddof=1) / np.sqrt(len(a))), "n": len(a), "per_species": {k: float(np.exp(v)) for k, v in per.items()},
                     "species_mean": float(np.exp(m)), "species_se": float(se)}  # fmt: skip
    for lo, hi in ((300, 700), (700, 1100), (1100, 1500), (1500, 1700), (2800, 3200)):
        s = (nu > lo) & (nu < hi)
        res["factor"][f"{lo}-{hi}"] = [float(np.exp(np.log(a[s]).mean())), float(np.log(a[s]).std(ddof=1) / np.sqrt(s.sum())), int(s.sum())]
    print(json.dumps(res["factor"], indent=1))
    for lo, hi in ((0, 300), (300, 700), (700, 1100), (1100, 1500), (1500, 1700), (2800, 3200)):
        got, want, n = [], [], 0
        for sp in SPECIES:
            r = np.array(res["modes"][sp])
            s = (r[:, 0] > lo) & (r[:, 0] < hi)
            count = {"EC": 374, "DMC": 345, "EMC": 281, "VC": 19, "PF6": 91}[sp]
            z = np.load(f"{d}/c_{sp}.npz")["mode"].sum(1)[:, 6:][:, s]
            got.append(z.sum(1) * count)
            want.append(r[s, 6].sum() * count)
            n += count * int(s.sum())
        g, e = mean_se(np.sum(got, 0) / n)
        w = sum(want) / n
        res["ranges"][f"{lo}-{hi}"] = {"T_K": float(g), "se": float(e), "expected": float(w), "modes_in_box": n}
        print(f"{lo:5d}-{hi:<5d} T {g:7.2f} +- {e:4.2f}  expected {w:7.2f}  ratio {g / w:.4f} +- {e / w:.4f}  ({n} modes)")
    Path(out).write_text(json.dumps(res, indent=0))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
