"""Share of each part of the molecular stress in the viscosity: V/kT * integral of <P_part(0) P_total(t)>, lags 1 ps .. cut, trapezoid.

    ucmd-analysis/.venv/bin/python shares.py SPLITDIR A1 > shares.json
SPLITDIR has the npz files of stress_split.py. The project's shear components, skip (100 ps), temperature T0 and cut-off lags are used.
Error: jackknife over blocks of time origins (3 per run). Both time orders are averaged.
"""

import json
import sys
from pathlib import Path

import numpy as np

KB = 0.00831446261815324  # kJ/mol/K
BAR = 1e25 / 6.02214076e23
T0 = {"T45": 318.15, "T25": 298.15, "Tm20": 253.15}
CUT = {"T45": 82, "T25": 61, "Tm20": 81}  # ps, the project's t_cut (eta_*.json of the summary), rounded
BAD = {"T25_s3a"}  # fails the T_com check
SKIP, BLOCKS = 100, 3
GROUP = {"EC": "cyc", "VC": "cyc", "DMC": "lin", "EMC": "lin", "Li": "ion", "PF6": "ion"}


def shear(p):
    """last axis xx yy zz xy xz yz -> the project's five components"""
    return np.stack([p[..., 3], p[..., 4], p[..., 5], (p[..., 0] - p[..., 1]) / 2, (p[..., 1] - p[..., 2]) / 2], -1)


def load(path):
    z = np.load(path)
    sp = [str(s) for s in z["species"]]
    w = shear(z["w"])
    parts, p = {}, 0
    for i, a in enumerate(sp):
        for b in sp[i:]:
            g = "-".join(sorted((GROUP[a], GROUP[b])))
            for name, v in (("r12", w[:, p, 0]), ("r6", w[:, p, 1]), ("coul", w[:, p, 2] + w[:, p, 3])):
                parts[f"{name} {g}"] = parts.get(f"{name} {g}", 0) + v
            p += 1
    parts["kinetic"] = shear(z["kin"]).sum(1)
    return parts, float(np.mean(z["L"])) ** 3, z["step"]


def eta(a, tot, V, T, cut, k0=1, dt=1.0, every=1):
    """per block of origins: running integral from lag k0 to cut (lags in units of dt = `every` rows), mPa s"""
    n = len(tot) - cut * every
    c = np.empty((BLOCKS, cut + 1))
    for k in range(cut + 1):
        x = (a[:n] * tot[k * every : n + k * every] + tot[:n] * a[k * every : n + k * every]).mean(1) / 2
        c[:, k] = [b.mean() for b in np.array_split(x, BLOCKS)]
    s = (c[:, k0:-1] + c[:, k0 + 1 :]) / 2 * dt
    # (kJ/mol/nm^3)^2 nm^3 ps / (kJ/mol) = kJ/mol/nm^3 ps ; 1 bar = 1e5 Pa ; 1e5 Pa ps = 1e-7 Pa s = 1e-4 mPa s
    return np.cumsum(s, 1) * V / (KB * T) / BAR * 1e-4


def jack(num, den=None):
    n = len(num)
    f = (lambda i: num[i].mean()) if den is None else (lambda i: num[i].mean() / den[i].mean())
    j = np.array([f(np.arange(n) != i) for i in range(n)])
    return float(f(np.arange(n) >= 0)), float(np.sqrt((n - 1) / n * ((j - j.mean()) ** 2).sum()))


def main():
    split, a1 = Path(sys.argv[1]), Path(sys.argv[2])
    out = {}
    for tag, T in T0.items():
        cur, logc, zero = {}, [], []
        runs = [f for f in sorted(split.glob(f"gk_{tag}_s*.npz")) if f.stem[3:] not in BAD]
        for f in runs:
            parts, V, _ = load(f)
            parts = {k: v[SKIP:] for k, v in parts.items()}
            tot = sum(parts.values())
            for k, v in {**parts, "total": tot}.items():
                cur.setdefault(k, []).append(eta(v, tot, V, T, CUT[tag]))
            zero.append(float((tot**2).mean() * V / (KB * T) / BAR * 1e-4))  # GPa: mPa s / ps
            t = np.loadtxt(a1 / f"runs/gk/{f.stem[3:]}/out/thermo.tsv", usecols=range(9, 15))
            t = shear(t)[round(SKIP / 0.003) :]
            t = t[: len(t) // 33 * 33].reshape(-1, 33, 5).mean(1)  # 0.099 ps means take out the bond vibrations
            logc.append(eta(t, t, V, T, round(CUT[tag] / 0.99), 1, 0.99, 10))
        if not runs:
            continue
        cur = {k: np.concatenate(v) for k, v in cur.items()}
        logc = np.concatenate(logc)
        end = {k: v[:, -1] for k, v in cur.items()}
        tot = end["total"]
        d = {"runs": [f.stem[3:] for f in runs], "cut_ps": CUT[tag], "eta_slow_mPa_s": jack(tot), "eta_slow_from_log": jack(logc[:, -1]), "difference": jack(tot - logc[:, -1])}
        d["sum_of_parts_minus_total"] = float(abs(sum(v for k, v in end.items() if k != "total") - tot).max() / abs(tot).max())
        d["G_molecular_lag0_GPa"] = float(np.mean(zero))
        pairs = sorted({k.split()[1] for k in end if " " in k})
        sums = {f"LJ {g}": end[f"r12 {g}"] + end[f"r6 {g}"] for g in pairs} | {f"Coulomb {g}": end[f"coul {g}"] for g in pairs}
        sums["kinetic"] = end["kinetic"]
        for g in pairs:
            sums[f"all {g}"] = sums[f"LJ {g}"] + sums[f"Coulomb {g}"]
        sums["LJ"] = sum(sums[f"LJ {g}"] for g in pairs)
        sums["Coulomb"] = sum(sums[f"Coulomb {g}"] for g in pairs)
        sums["r12"], sums["r6"] = (sum(end[f"{x} {g}"] for g in pairs) for x in ("r12", "r6"))
        lin, ion = [g for g in pairs if "lin" in g], [g for g in pairs if "ion" in g]
        sums["(a) LJ with a linear molecule"] = sum(sums[f"LJ {g}"] for g in lin)
        sums["(a') all with a linear molecule"] = sum(sums[f"all {g}"] for g in lin)
        sums["(b) Coulomb + LJ with an ion"] = sums["Coulomb"] + sum(sums[f"LJ {g}"] for g in ion)
        sums["(c) all with an ion"] = sum(sums[f"all {g}"] for g in ion)
        for g in pairs:
            sums[f"r12 {g}"], sums[f"r6 {g}"] = end[f"r12 {g}"], end[f"r6 {g}"]
        d["share"] = {k: [round(x, 3) for x in jack(v, tot)] for k, v in sums.items()}
        half = CUT[tag] // 2
        d["share_at_half_cut"] = {}
        for k in ("LJ", "Coulomb", "(a) LJ with a linear molecule", "(c) all with an ion"):
            names = {"LJ": [f"{x} {g}" for x in ("r12", "r6") for g in pairs], "Coulomb": [f"coul {g}" for g in pairs]}.get(k)
            if k.startswith("(a)"):
                names = [f"{x} {g}" for x in ("r12", "r6") for g in lin]
            if k.startswith("(c)"):
                names = [f"{x} {g}" for x in ("r12", "r6", "coul") for g in ion]
            d["share_at_half_cut"][k] = [round(x, 3) for x in jack(sum(cur[n][:, half - 2] for n in names), cur["total"][:, half - 2])]
        out[tag] = d
    print(json.dumps(out, indent=1))


main()
