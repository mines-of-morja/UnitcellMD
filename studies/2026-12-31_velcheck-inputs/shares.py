"""Share of each part of the molecular stress in the slow part of the viscosity, lags 1 ps .. cut.

    ucmd-analysis/.venv/bin/python shares.py SPLITDIR OUT.json TAG=RUNSDIR [...]      TAG: T45 T25 Tm20 EMC
SPLITDIR has the npz files of stress_split.py. Shear components, skip and temperature T0 are the project's, the cut-off lag is its t_cut.
Two estimators of eta_part = V/kT * integral of <P_part(0) P_total(t)>, both time orders averaged, both additive:
  frames  both factors from the 1 ps frames, trapezoid (this is the total that E14 compares with the log);
  log     P_total(t) from the logged tensor (every 2 or 3 fs): eta_part = V/kT <P_part(0) J(0)>, J = half the integral over 1 ps < |t| < cut. Less noise.
In "log" the fast part F of the total (frame value minus the log's mean over 1 ps) is taken off every part with its regression factor: F has no
correlation with J beyond noise (`fast_leak`; `leak_expected` is the same from all origins of the log), so this only removes noise.
Errors: jackknife over the runs; `share_block_errors` has the jackknife over 3 blocks of time origins per run.
"""

import json
import sys
from pathlib import Path

import numpy as np

KB = 0.00831446261815324  # kJ/mol/K
BAR = 1e25 / 6.02214076e23
# T0/K, cut/ps (eta_*.json of the 2026-12-29 summary; V-1's result for EMC), skip/ps, runs that fail the T_com check
SETS = {
    "T45": (318.15, 82, 100, ()),
    "T25": (298.15, 61, 100, ("T25_s3a",)),
    "Tm20": (253.15, 81, 100, ()),
    "Tm20x2": (
        253.15,
        160,
        100,
        (),
    ),  # the project's cut keeps two thirds of eta at -20 C; twice the cut as a look at the rest
    "EMC": (298.15, 48, 50, ()),
}
BLOCKS = 3
GROUP = {
    "EC": "cyc",
    "VC": "cyc",
    "DMC": "lin",
    "EMC": "lin",
    "Li": "ion",
    "PF6": "ion",
}


def shear(p):
    """last axis xx yy zz xy xz yz -> the project's five components"""
    return np.stack(
        [
            p[..., 3],
            p[..., 4],
            p[..., 5],
            (p[..., 0] - p[..., 1]) / 2,
            (p[..., 1] - p[..., 2]) / 2,
        ],
        -1,
    )


def load(path):
    z = np.load(path)
    sp = [str(s) for s in z["species"]]
    w = shear(z["w"])
    parts, p = {}, 0
    for i, a in enumerate(sp):
        for b in sp[i:]:
            g = "-".join(sorted((GROUP[a], GROUP[b])))
            for name, v in (
                ("r12", w[:, p, 0]),
                ("r6", w[:, p, 1]),
                ("coul", w[:, p, 2] + w[:, p, 3]),
            ):
                parts[f"{name} {g}"] = parts.get(f"{name} {g}", 0) + v
            p += 1
    parts["kinetic"] = shear(z["kin"]).sum(1)
    return parts, float(np.mean(z["L"])) ** 3


def blocks(x):
    return np.array([b.mean() for b in np.array_split(x, BLOCKS)])


def eta_frames(a, tot, cut):
    """per block of origins: trapezoid from lag 1 to cut"""
    n = len(tot) - cut
    c = np.array(
        [
            blocks((a[:n] * tot[k : n + k] + tot[:n] * a[k : n + k]).mean(1) / 2)
            for k in range(1, cut + 1)
        ]
    )
    return c.sum(0) - (c[0] + c[-1]) / 2


def windows(log, t_frames, cut, dt):
    """J and the 1 ps mean of the logged stress around each frame, from the running integral"""
    run = np.concatenate(
        [np.zeros((1, 5)), np.cumsum((log[1:] + log[:-1]) / 2 * dt, 0)]
    )
    at = lambda t: np.stack(
        [np.interp(t, np.arange(len(log)) * dt, run[:, c]) for c in range(5)], 1
    )
    t = t_frames
    J = lambda c: (at(t + c) - at(t + 1) + at(t - 1) - at(t - c)) / 2
    return J(cut), J(cut / 2), at(t + 0.5) - at(t - 0.5)


def log_only(log, cut, skip, dt):
    """from all origins of the log: the integral over lag 0 to 1 ps, and <F J> with F = 0.1 ps mean minus 1 ps mean"""
    run = np.concatenate(
        [np.zeros((1, 5)), np.cumsum((log[1:] + log[:-1]) / 2 * dt, 0)]
    )
    n = lambda t: round(t / dt)
    i = np.arange(n(skip + cut), len(log) - n(cut) - 2)
    J = (run[i + n(cut)] - run[i + n(1)] + run[i - n(1)] - run[i - n(cut)]) / 2
    F = (run[i + n(0.05)] - run[i - n(0.05)]) / (2 * n(0.05) * dt) - (
        run[i + n(0.5)] - run[i - n(0.5)]
    )
    return (log[i] * (run[i + n(1)] - run[i - n(1)]) / 2).mean(), (F * J).mean()


def jack(num, den=None, by_run=True):
    if by_run:
        num = num.reshape(-1, BLOCKS).mean(1)
        den = None if den is None else den.reshape(-1, BLOCKS).mean(1)
    n = len(num)
    f = (
        (lambda i: num[i].mean())
        if den is None
        else (lambda i: num[i].mean() / den[i].mean())
    )
    j = np.array([f(np.arange(n) != i) for i in range(n)])
    return [
        round(float(f(np.arange(n) >= 0)), 3),
        round(float(np.sqrt((n - 1) / n * ((j - j.mean()) ** 2).sum())), 3),
    ]


def table(end, pairs):
    """parts and the sums named in the README, E15 and (a) to (d)"""
    s = {f"LJ {g}": end[f"r12 {g}"] + end[f"r6 {g}"] for g in pairs} | {
        f"Coulomb {g}": end[f"coul {g}"] for g in pairs
    }
    s |= {f"all {g}": s[f"LJ {g}"] + s[f"Coulomb {g}"] for g in pairs}
    s["LJ"], s["Coulomb"] = (
        sum(s[f"{x} {g}"] for g in pairs) for x in ("LJ", "Coulomb")
    )
    s["r12"], s["r6"] = (sum(end[f"{x} {g}"] for g in pairs) for x in ("r12", "r6"))
    s["kinetic"] = end["kinetic"]
    if len(pairs) > 1:
        lin, ion = [g for g in pairs if "lin" in g], [g for g in pairs if "ion" in g]
        s["(a) LJ with a linear molecule"] = sum(s[f"LJ {g}"] for g in lin)
        s["(a2) all with a linear molecule"] = sum(s[f"all {g}"] for g in lin)
        s["(b) Coulomb + LJ with an ion"] = s["Coulomb"] + sum(
            s[f"LJ {g}"] for g in ion
        )
        s["(c) all with an ion"] = sum(s[f"all {g}"] for g in ion)
        s["no ion"] = sum(s[f"all {g}"] for g in pairs if g not in ion)
    return s


def main():
    split, dst = Path(sys.argv[1]), Path(sys.argv[2])
    out = {}
    for tag, runs in (a.split("=") for a in sys.argv[3:]):
        T, cut, skip, bad = SETS[tag]
        fr, lg, half, raw, logc, leak, g0, used, lo = {}, {}, {}, {}, [], [], [], [], []
        for f in sorted(
            split.glob(
                f"gk_{tag.removesuffix('x2')}_s*.npz" if tag != "EMC" else "emc_s*.npz"
            )
        ):
            run = f.stem.removeprefix("gk_")
            if run in bad:
                continue
            used.append(run)
            parts, V = load(f)
            fac = V / (KB * T) / BAR * 1e-4  # bar^2 ps -> mPa s
            tot = sum(parts.values())
            t = np.arange(len(tot), dtype=float)
            log = np.loadtxt(
                Path(runs) / run / "out/thermo.tsv", usecols=(1, *range(9, 15))
            )
            dt = log[1, 0] - log[0, 0]  # 3 fs in A1, 2 fs in the EMC runs
            assert log[0, 0] == 0 and np.allclose(np.diff(log[:, 0]), dt, atol=2e-6)
            log = shear(log[:, 1:])
            keep = (t >= skip + cut) & (t <= t[-1] - cut - 1)
            lo.append(np.array(log_only(log, cut, skip, dt)) * fac)
            J, Jh, mean = windows(log, t[keep], cut, dt)
            F = tot[keep] - mean
            leak.append(blocks((F * J).mean(1)) * fac)
            logc.append(blocks((mean * J).mean(1)) * fac)
            g0.append((tot[skip:] ** 2).mean() * fac)
            for k, v in parts.items():
                a = (v[keep] * F).sum() / (F * F).sum()
                fr.setdefault(k, []).append(eta_frames(v[skip:], tot[skip:], cut) * fac)
                raw.setdefault(k, []).append(blocks((v[keep] * J).mean(1)) * fac)
                lg.setdefault(k, []).append(
                    blocks(((v[keep] - a * F) * J).mean(1)) * fac
                )
                half.setdefault(k, []).append(
                    blocks(((v[keep] - a * F) * Jh).mean(1)) * fac
                )
        if not used:
            continue
        fr, raw, lg, half = (
            {k: np.concatenate(v) for k, v in d.items()} for d in (fr, raw, lg, half)
        )
        logc = np.concatenate(logc)
        pairs = sorted({k.split()[1] for k in lg if " " in k})
        sm = lambda d: sum(d.values())
        d = {
            "runs": used,
            "cut_ps": cut,
            "G_molecular_lag0_GPa": round(float(np.mean(g0)), 2),
            "eta_slow_mPa_s": {
                "frames": jack(sm(fr)),
                "log": jack(logc),
                "frames minus log": jack(sm(fr) - logc),
                "sum of parts minus log": jack(sm(lg) - logc),
                "fast_leak": jack(np.concatenate(leak)),
                "leak_expected": round(float(np.mean(lo, 0)[1]), 3),
                "fast part, lag 0 to 1 ps, from the log": round(
                    float(np.mean(lo, 0)[0]), 2
                ),
            },
        }
        for name, e in (
            ("share", lg),
            ("share_without_noise_removal", raw),
            ("share_frames", fr),
            ("share_half_cut", half),
        ):
            d[name] = {k: jack(v, sm(e)) for k, v in table(e, pairs).items()}
        d["LJ_share_leaving_one_run_out"] = [
            round(float(np.delete(a, i).mean() / np.delete(b, i).mean()), 2)
            for a, b in [
                (
                    table(lg, pairs)["LJ"].reshape(-1, BLOCKS).mean(1),
                    sm(lg).reshape(-1, BLOCKS).mean(1),
                )
            ]
            for i in range(len(a))
        ]
        d["eta_slow_by_run_from_log"] = [
            round(float(x), 2) for x in logc.reshape(-1, BLOCKS).mean(1)
        ]
        d["share_block_errors"] = {
            k: jack(v, sm(lg), by_run=False) for k, v in table(lg, pairs).items()
        }
        d["share_by_run"] = {
            k: [
                round(float(x), 2)
                for x in v.reshape(-1, BLOCKS).mean(1)
                / sm(lg).reshape(-1, BLOCKS).mean(1)
            ]
            for k, v in table(lg, pairs).items()
            if k[0] in "(LCn" and "-" not in k
        }
        d["r12_r6_by_pair"] = {k: jack(v, sm(lg)) for k, v in lg.items() if k[0] == "r"}
        out[tag] = d
    dst.write_text(json.dumps(out, indent=1))


main()
