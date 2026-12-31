"""Times, activation energies and their relation to the viscosity from the outputs of motion.py.

usage: motion_table.py DIR OUT.json      (DIR holds T25_s1.json, ..., salt20_s1.json, solv20_s1.json, emc_s1.json)
"""

import json
import sys
from functools import partial
from pathlib import Path

import numpy as np
from scipy.optimize import curve_fit
from scipy.special import gamma, gammaincc

HERE = Path(__file__).resolve().parent
R = 8.31446261815324e-3
T = {"Tm20": 253.15, "Tm5": 268.15, "T10": 283.15, "T25": 298.15, "T45": 318.15}
A1 = json.loads((HERE.parent / "2026-12-21_gruber-m1-control-A1/result/result.json").read_text())[
    "points"
]
KEY = {"Tm20": "-20", "Tm5": "-5", "T10": "10", "T25": "25", "T45": "45"}
SOLV = ("EC", "DMC", "EMC")
# Best viscosity (mPa s) and half its range, sister study velcheck-transport, README 4.4: the reported
# Green-Kubo fit reads too low, most in the cold. Came out after MOTION.md section 1 was fixed.
BEST = {
    "T45": (4.9, 0.65),
    "T25": (8.8, 0.95),
    "T10": (17, 2.5),
    "Tm5": (35, 5.5),
    "Tm20": (125, 55),
}


def tau(t, c):
    """Integral time (ps) of a correlation function with c(0) = 1; None where it does not decay enough.

    Stretched exponential A exp(-(t/k)^b) fitted for 0.8 > c > 0.05; trapezoid before the first
    fitted point. The flag says how far c has fallen inside the data.
    """
    t, c = np.asarray(t), np.asarray(c, float)
    below = np.flatnonzero(c <= 0.05)
    end = below[0] if len(below) else len(c)
    use = np.flatnonzero((c < 0.8) & (np.arange(len(c)) < end))
    if len(use) < 4:
        return None
    x, y = t[use], c[use]
    k0 = np.interp(-np.exp(-1) * y[0], -y, x)
    f = lambda q, a, k, b: a * np.exp(-((q / k) ** b))
    try:
        (a, k, b), _ = curve_fit(f, x, y, p0=(min(1, y[0] * 1.1), k0, 0.7),
                                 bounds=((0.05, 1e-3, 0.2), (1.2, 1e7, 1.3)), maxfev=20000)  # fmt: skip
    except RuntimeError:
        return None
    i = use[0]
    head = np.trapezoid(np.r_[1.0, c[: i + 1]], np.r_[0.0, t[: i + 1]])
    tail = a * k / b * gamma(1 / b) * gammaincc(1 / b, (x[0] / k) ** b)
    return {"tau": float(head + tail), "beta": float(b), "amp": float(a), "c_last": float(y[-1])}


def one(d):
    """All times of one run, 1/D-like quantities included, as {name: value}."""
    t = np.array(d["lag_ps"])
    out, info = {}, {}
    for s, m in d["motion"].items():
        for q in ("C1", "C2", "C2_free", "C2_bound"):
            if q in m and None not in m[q]:
                r = tau(t, m[q])
                if r:
                    out[f"{q} {s}"], info[f"{q} {s}"] = r["tau"], r
        msd = np.array(m["msd"])
        sl = np.gradient(np.log(msd), np.log(t))
        a2 = np.array(m["alpha2"])
        i = int(np.argmax(a2))
        out[f"a2 peak {s}"], out[f"a2 time {s}"], out[f"top10 {s}"] = a2[i], t[i], m["top10"][i]
        out[f"min slope {s}"], out[f"slope time {s}"] = sl.min(), t[np.argmin(sl)]
        j = np.flatnonzero((t >= 0.08 * t[-1]) & (t <= 0.5 * t[-1]))
        out[f"D {s}"] = float(
            1e3 * (msd[j[-1]] - msd[j[0]]) / (6 * (t[j[-1]] - t[j[0]]))
        )  # 1e-9 m2/s
        out[f"cage nm {s}"] = msd[np.argmin(sl)] ** 0.5
        out[f"msd at 2ps {s}"] = float(np.interp(2.0, t, msd))
        for lim in (0.1, 0.3):  # time to move so many nm
            if msd[-1] > lim**2:
                out[f"t({lim} nm) {s}"] = float(
                    np.exp(np.interp(2 * np.log(lim), np.log(msd), np.log(t)))
                )
        if "msd_free" in m and None not in m["msd_free"]:
            for q in ("free", "bound"):
                ms = np.array(m[f"msd_{q}"])
                if ms[-1] > 0.09:
                    out[f"t(0.3 nm) {q} {s}"] = float(
                        np.exp(np.interp(2 * np.log(0.3), np.log(ms), np.log(t)))
                    )
    for p, c in d["contact"].items():
        cc = (np.array(c["c"]) - c["chance"]) / (1 - c["chance"])
        r = tau(t, cc)
        if r:
            out[f"contact {p}"], info[f"contact {p}"] = r["tau"], r
        out[f"per molecule {p}"] = c.get("per_Li", c.get("neighbours"))
    for s, v in d["bound_share"].items():
        out[f"bound share {s}"] = v
    return out, info


def group(folder, tag):
    runs = [one(json.loads(f.read_text())) for f in sorted(Path(folder).glob(f"{tag}_s?.json"))]
    res = {}
    for k in runs[0][0] if runs else ():
        v = [r[0][k] for r in runs if k in r[0]]
        if len(v) == len(runs):
            res[k] = [
                float(np.mean(v)),
                float(np.std(v, ddof=1) / len(v) ** 0.5) if len(v) > 1 else None,
            ]
            if k in runs[0][1]:
                res[k] += [
                    round(float(np.mean([r[1][k][q] for r in runs if k in r[1]])), 3)
                    for q in ("beta", "c_last")
                ]
    return res


# Time (ps) after which half of the slow viscosity is still to come, and mean stress relaxation time
# (velcheck-transport, README 5); used only for the state of the molecules at that time (post hoc).
HALF = {"T45": 13, "T25": 18, "T10": 32, "Tm5": 51, "Tm20": 210}
TAU_S = {"T45": 8, "T25": 13, "T10": 24, "Tm5": 44, "Tm20": 135}


def at_time(folder, tag, when):
    """Mean over the replicas of displacement (nm) and rotation left (C2) at one time."""
    res = {}
    for f in sorted(Path(folder).glob(f"{tag}_s?.json")):
        d = json.loads(f.read_text())
        t = np.log(d["lag_ps"])
        at = partial(np.interp, np.log(when), t)
        for s in SOLV:
            m = d["motion"][s]
            for q in ("msd", "msd_free", "msd_bound"):
                v = np.exp(at(np.log(m[q]))) ** 0.5
                res.setdefault(f"{q.replace('msd', 'rms')} {s}", []).append(v)
            for q in ("C2_free", "C2_bound"):
                res.setdefault(f"{q} {s}", []).append(at(m[q]))
        for p, c in d["contact"].items():
            cc = (np.array(c["c"]) - c["chance"]) / (1 - c["chance"])
            res.setdefault(f"contact {p}", []).append(at(cc))
    return {k: round(float(np.mean(v)), 4) for k, v in res.items()}


def line(x, y, e):
    """Weighted straight line: slope, error (scaled by chi if chi^2/dof > 1), chi^2/dof."""
    w = 1 / np.asarray(e) ** 2
    A = np.vstack([np.ones_like(x), x]).T
    C = np.linalg.inv(A.T @ (w[:, None] * A))
    p = C @ (A.T @ (w * y))
    chi = float((w * (y - A @ p) ** 2).sum() / (len(x) - 2))
    return float(p[1]), float(np.sqrt(C[1, 1] * max(1, chi))), chi


def main(folder, out):
    g = {t: group(folder, t) for t in (*T, "salt20", "solv20", "emc", "dense")}
    g = {k: v for k, v in g.items() if v}
    if (
        "dense" in g
    ):  # 60 ps are too short for any integral time: only its short-time motion is used
        g["dense"] = {
            k: v for k, v in g["dense"].items() if not k.startswith(("C1", "C2", "contact"))
        }
    ts = [t for t in T if t in g]
    if len(ts) < 3:  # only the comparison runs so far
        for k in sorted({k for v in g.values() for k in v}):
            print(
                f"{k:24s}"
                + "  ".join(f"{t}: {g[t][k][0]:.4g}({g[t][k][1] or 0:.2g})" for t in g if k in g[t])
            )
        return
    x = np.array([1 / (R * T[t]) for t in ts])
    eta = np.array([A1[KEY[t]]["eta"]["eta_mPa_s"] for t in ts])
    se = np.array([A1[KEY[t]]["eta"]["by_replica_mPa_s"]["se"] for t in ts])
    se = np.maximum(se, [A1[KEY[t]]["eta"]["eta_sd_mPa_s"] for t in ts]) / eta
    best = np.array([BEST[t][0] for t in ts])
    sb = np.array([BEST[t][1] / BEST[t][0] for t in ts])
    ea = {
        "eta best": line(x, np.log(best), sb),
        "eta": line(x, np.log(eta), se),
        "eta/T": line(x, np.log(eta / [T[t] for t in ts]), se),
    }
    rel, relb = {}, {}
    series = {k: ([g[t][k][0] for t in ts], [g[t][k][1] for t in ts]) for k in g[ts[0]]
              if all(k in g[t] for t in ts) and k.startswith(("C1", "C2", "t(", "contact"))}  # fmt: skip
    for s in ("Li", "PF6", *SOLV):
        D = [A1[KEY[t]]["transport"]["D_1e-10_m2_s"][s] for t in ts]
        series[f"1/D {s}"] = ([1 / d["mean"] for d in D], [d["se"] / d["mean"] ** 2 for d in D])
    for k, (v, e) in series.items():
        v, rele = np.array(v), np.maximum(np.array(e) / np.array(v), 0.02)
        ea[k] = line(x, np.log(v), rele)
        b = line(np.log(eta), np.log(v), np.hypot(rele, se))
        rel[k] = b
        relb[k] = line(np.log(best), np.log(v), np.hypot(rele, sb))
    res = {
        "points": g,
        "Ea_kJ_mol": ea,
        "slope_vs_ln_eta": rel,
        "slope_vs_ln_eta_best": relb,
        "T": ts,
    }
    res["at_half_of_slow_viscosity"] = {t: at_time(folder, t, HALF[t]) for t in ts}
    res["at_stress_time"] = {t: at_time(folder, t, TAU_S[t]) for t in ts}
    # D and rotation against the best viscosity: constant if both follow it (D of the box, not corrected)
    res["D_eta_over_T"] = {
        f"{t} {s}": g[t][f"D {s}"][0] * BEST[t][0] / T[t] for t in ts for s in SOLV
    }
    res["tau2free_T_over_eta"] = {
        f"{t} {s}": g[t][f"C2_free {s}"][0] * T[t] / BEST[t][0] for t in ts for s in SOLV
    }
    Path(out).write_text(json.dumps(res, indent=1) + "\n")
    print(
        f"Ea eta {ea['eta'][0]:.1f} +- {ea['eta'][1]:.1f}  eta/T {ea['eta/T'][0]:.1f}  best {ea['eta best'][0]:.1f} +- {ea['eta best'][1]:.1f}"
    )
    keys = sorted({k for v in g.values() for k in v}, key=lambda k: (k.split()[0], k))
    print(f"{'':24s}" + "".join(f"{t:>17s}" for t in g) + "      Ea      d ln/d ln eta")
    for k in keys + [k for k in series if k.startswith("1/D")]:
        if k in series and k not in keys:
            row = "".join(
                f"{v:10.4g}({e:6.2g})" if e else "" for v, e in zip(*series[k], strict=True)
            )
        else:
            row = "".join(f"{g[t][k][0]:9.4g}({g[t][k][1]:6.2g})" if k in g[t] and g[t][k][1] is not None else
                          (f"{g[t][k][0]:9.4g}(  1run)" if k in g[t] else f"{'-':>17s}") for t in g)  # fmt: skip
        extra = (
            f"  {ea[k][0]:5.1f}({ea[k][1]:.1f})  {rel[k][0]:.2f}({rel[k][1]:.2f})  {relb[k][0]:.2f}({relb[k][1]:.2f})"
            if k in ea
            else ""
        )
        print(f"{k:24s}{row}{extra}")


main(*sys.argv[1:3])
