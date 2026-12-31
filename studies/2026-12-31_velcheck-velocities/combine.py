"""Combine the outputs of speeds.py: measured against expected, errors, chi-square, patterns.

usage: combine.py DIR_OF_SPEEDS_JSON OUT.json      (prints the tables of the README)

Error of a run's temperature: T sqrt(2 g / (n_dof n_frames)); g >= 1 is the statistical inefficiency,
measured from the scatter of the ten blocks of every run, pooled over all runs of the same kind.
"""

import json
import sys
from pathlib import Path

import numpy as np
from scipy import stats

from velo import FORMULA, IUPAC, dump

HERE = Path(__file__).resolve().parent
DEXP = json.loads((HERE / "expected_dT.json").read_text())
CHARGED = ("Li", "PF6")


def d_over_t(kind, name):
    """D/T0 from the forces, mean over the five temperatures (D is proportional to T)."""
    return np.mean([r[kind][name] / r["T0_K"] for r in DEXP.values()])


def expected(t0, kind, name, half):
    return t0 * (1 + (1 / 3 if half else -2 / 3) * d_over_t(kind, name))


def load(folder):
    lines = [ln.split("\t") for ln in (HERE / "runs.tsv").read_text().splitlines() if ln[0] != "#"]
    runs = {}
    for label, *_, flag in lines:
        f = Path(folder) / (label.replace("/", "_") + ".json")
        if f.is_file():
            runs[label] = {**json.loads(f.read_text()), "flag": flag, "set": label.split("/")[0]}
    return runs


def dof(r, kind, name):
    if kind == "element":
        return 3 * r["natom"][name]
    nat = sum(FORMULA[name].values())
    return r["count"][name] * (3 * nat - 6 if kind == "internal" else 3)


def table(runs, kind):
    """rows: label, name, T0, expected, measured, naive error; plus pooled g per name."""
    rows, g = [], {}
    for label, r in runs.items():
        for n, blocks in r["T_K"][kind].items():
            b = np.array(blocks)
            naive = b.mean() * np.sqrt(2 / (dof(r, kind, n) * r["frames"]))
            key = (n, r["set"] == "M1big-dense")  # its frames are 0.08 ps apart, so its own g
            g.setdefault(key, []).append(b.var(ddof=1) / (len(b) * naive**2))
            rows.append(
                [
                    label,
                    n,
                    r["T0_K"],
                    expected(r["T0_K"], kind, n, r["flag"] == "half"),
                    b.mean(),
                    naive,
                ]
            )
    g = {n: max(1.0, float(np.mean(v))) for n, v in g.items()}
    for row in rows:
        row[5] *= np.sqrt(g[row[1], row[0].startswith("M1big-dense")])
    return rows, {n: v for (n, dense), v in g.items() if not dense}


def pool(rows):
    """Inverse-variance mean of T_measured/T_expected - 1, its error, chi^2 and p about ZERO."""
    d = np.array([(r[4] - r[3]) / r[3] for r in rows])
    e = np.array([r[5] / r[3] for r in rows])
    w = 1 / e**2
    m, chi2 = float((w * d).sum() / w.sum()), float(((d / e) ** 2).sum())
    return {"dT_pct": 100 * m, "se_pct": float(100 / np.sqrt(w.sum())), "chi2": chi2, "n": len(d),
            "p": float(stats.chi2.sf(chi2, len(d)))}  # fmt: skip


def show(title, p):
    print(f"{title:28s} T/T_exp-1 = {p['dT_pct']:+7.3f} +- {p['se_pct']:.3f} %   speed ratio "
          f"{(1 + p['dT_pct'] / 100) ** 0.5:.5f} +- {p['se_pct'] / 200:.5f}   chi2 {p['chi2']:6.1f}/{p['n']:3d}  p={p['p']:.3g}")  # fmt: skip


def shape(runs, name, key):
    """Pooled histogram of the scaled centre velocities against the expected law, no fitted width."""
    o, e = 0, 0
    for r in runs.values():
        if name not in r["count"]:
            continue
        h = np.array(r[key][name], float)
        f = expected(r["T0_K"], "centre", name, r["flag"] == "half") / r["T0_K"]
        q = np.arange(41) / 40
        if key == "hist_component":
            c = stats.norm.cdf(stats.norm.ppf(q) / f**0.5)
        else:
            c = stats.chi2.cdf(stats.chi2.ppf(q, 3) / f, 3)
        o, e = o + h, e + h.sum() * np.diff(c)
    chi2 = float(((o - e) ** 2 / e).sum())
    return {"n": int(o.sum()), "chi2": chi2, "dof": 40, "p": float(stats.chi2.sf(chi2, 40)),
            "max_bin_dev_pct": float(100 * np.abs(o / e - 1).max())}  # fmt: skip


def main(folder, out):
    runs = load(folder)
    ucmd = {k: r for k, r in runs.items() if r["flag"] in ("on", "half")}
    a1 = {k: r for k, r in ucmd.items() if r["set"].startswith("A1")}
    res = {
        "runs": len(ucmd),
        "runs_A1": len(a1),
        "frames_A1": sum(r["frames"] for r in a1.values()),
    }
    fm = {}
    for r in runs.values():
        fm.update({e: max(fm.get(e, 0), abs(m / IUPAC[e] - 1)) for e, m in r["file_mass"].items() if r["flag"] != "drude" or e != "H"})  # fmt: skip
    res["file_mass_over_iupac_minus_1_max"] = fm
    print("file mass / IUPAC - 1:", {e: f"{v:.1e}" for e, v in fm.items()})
    for label, sub in (("A1", a1), ("all", ucmd)):
        res[label] = {}
        for kind in ("centre", "rotation", "internal", "element"):
            rows, g = table(sub, kind)
            print(f"\n== {label}: {kind}; g = " + ", ".join(f"{n} {v:.2f}" for n, v in g.items()))
            res[label][kind] = {"g": g}
            for n in g:
                p = pool([r for r in rows if r[1] == n])
                p["mean_offset_K"] = float(np.mean([r[4] - r[3] for r in rows if r[1] == n]))
                res[label][kind][n] = p
                show(n, p)
            res[label][kind]["pooled"] = pool(rows)
            show("all together", res[label][kind]["pooled"])
            if kind != "centre":
                continue
            groups = {"ions": lambda r: r[1] in CHARGED, "neutral": lambda r: r[1] not in CHARGED}
            for t in sorted({r[2] for r in rows}):
                groups[f"T0 = {t} K"] = lambda r, t=t: r[2] == t
            for st in sorted({r["set"] for r in sub.values()}):
                groups["set " + st] = lambda r, st=st: r[0].split("/")[0] == st
            for name, fn in groups.items():
                res[label][kind][name] = pool([r for r in rows if fn(r)])
                show("  " + name, res[label][kind][name])
            z = np.array([(r[4] - r[3]) / r[5] for r in rows])
            res[label][kind]["z_max"] = float(np.abs(z).max())
            print(
                f"  largest |z| {np.abs(z).max():.2f} of {len(z)}; rms z {np.sqrt((z**2).mean()):.3f}"
            )
        res[label]["shape"] = {}
        for n in FORMULA:
            if not any(n in r["count"] for r in sub.values()):
                continue
            a, b = shape(sub, n, "hist_component"), shape(sub, n, "hist_speed2")
            m = np.sum([r["moments"][n] for r in sub.values() if n in r["count"]], axis=0)
            k4, ek = (m[2] / m[0]) / (m[1] / m[0]) ** 2, np.sqrt(24 / m[0])
            ax = np.mean([r["axis_z2"][n] for r in sub.values() if n in r["count"]], axis=0)
            res[label]["shape"][n] = {"component": a, "speed": b, "kurtosis": [float(k4), float(ek)], "axis_z2": ax.tolist()}  # fmt: skip
            print(f"shape {label} {n:4s} n={a['n']:9d} component chi2/40 {a['chi2']:.1f} p={a['p']:.3f} | speed {b['chi2']:.1f} p={b['p']:.3f} | kurtosis {k4:.4f}+-{ek:.4f} | xyz {np.round(ax, 4)}")  # fmt: skip
    rows = []
    for r in ucmd.values():
        half = r["flag"] == "half"
        kp, ip = np.mean(r["kinetic_pressure_bar"]), r["ideal_pressure_bar"]
        rows.append([kp / ip - 1, np.sqrt(2 / (3 * r["molecules"] * r["frames"]))])
        r["_"] = (np.mean(r["T_all_K"]), r["T_set_K"], r["T_log_K"], half, kp, ip)
    d, e = np.array(rows).T
    res["kinetic_pressure"] = {"ratio_minus_1_pct": float(100 * np.average(d, weights=e**-2)), "se_pct": float(100 * (e**-2).sum() ** -0.5),
                               "bar": {k: [float(r["_"][4]), float(r["_"][5])] for k, r in ucmd.items()}}  # fmt: skip
    print("\nkinetic pressure / ideal - 1 (%):", res["kinetic_pressure"]["ratio_minus_1_pct"], "+-", res["kinetic_pressure"]["se_pct"])  # fmt: skip
    on = [r["_"][0] - r["_"][1] for r in ucmd.values() if not r["_"][3]]
    res["T_all_minus_target_K"] = [float(np.mean(on)), float(np.min(on)), float(np.max(on))]
    lg = [abs(r["_"][0] / r["_"][2] - 1) for r in ucmd.values() if r["flag"] == "on"]
    res["T_all_over_log_minus_1_max"] = float(np.max(lg))
    print("T_all - target (K), mean/min/max:", res["T_all_minus_target_K"], " |T_all/T_log-1| max", res["T_all_over_log_minus_1_max"])  # fmt: skip
    res["other"] = {k: {"T_all": float(np.mean(r["T_all_K"])), **{q: {n: float(np.mean(b)) for n, b in r["T_K"][q].items()} for q in ("centre", "rotation", "internal", "element")}} for k, r in runs.items() if r["flag"] not in ("on", "half")}  # fmt: skip
    print(json.dumps(res["other"], indent=1))
    dump(out, res)


main(*sys.argv[1:3])
