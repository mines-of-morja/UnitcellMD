"""Summary of 20 December 2026: what the fixed-charge model M1 describes of 1 M LiPF6 in EC:DMC:EMC 30:35:35 vol %
+ 1.5 wt % VC, and where the polarizable route stands.

Extends docs/research/summary_261215 (read that for the 1.5 ns → 20 ns correction and the MSD analysis). New here:
viscosity at 0, 25 and 45 °C with the readings fixed in that study's README; three 20 ns runs at 0 and 45 °C; pooled
Stefan–Maxwell coefficients at 0 and 45 °C; the pressure of the NVT runs; the M1 replicate (#83); the gas-phase
Li⁺–VC binding; the decisions of 19 December.

Every number is read or calculated here from:
  ../Lit/Gruber_2026_..._SI1.csv                                     measured eta, rho, sigma at 1 M (next to this repo)
  docs/research/summary/literature.json                              Gruber Table I constants
  docs/research/summary_261215/data/msd.json                         MSD slopes, free-Li⁺ blocks of the 20 ns runs
  tools/qm/results/li_binding_mp2_aug-cc-pvtz_vc.json                Li⁺–VC, MP2/aug-cc-pVTZ
  UCMD_RUNS/2026-12-12_gruber-vc-Tscan-M1/result/summary.json        density (NPT)
  UCMD_RUNS/2026-12-13_gruber-vc-nvt-Tscan-M1/result/                20 ns NVT at -20, 0, 45 °C (seed 1)
  UCMD_RUNS/2026-12-16_gruber-vc-nvt-T0T45-b/result/                 20 ns NVT at 0, 45 °C (seeds 2, 3)
  studies/2026-12-16_gruber-vc-viscosity-gk-T/result/viscosity_t_com_gated.json   η with the T_com rule applied (#119)
  UCMD_RUNS/2026-12-16_gruber-vc-viscosity-gk-T/result/viscosity.json  the first result, all runs averaged (superseded)
  UCMD_RUNS/2026-12-16_gruber-vc-nvt-Tm20-long/                      100 ns at -20 °C (progress only)
  UCMD_RUNS/2026-12-17_li-vc-binding/ff_q*.json                      Li⁺–VC with the M1 force field
  UCMD_STUDIES/2026-12-03_gruber-vc-nvt-25C, 2026-12-04_...-b        six 20 ns segments at 25 °C (local data)
Run with the ucmd-analysis interpreter (it pools Stefan–Maxwell with that study's pool_stefan_maxwell.py):
  UCMD_STUDIES=<checkout>/studies ucmd-analysis/.venv/bin/python docs/research/summary_261220/build.py
Output: out/summary.html, out/summary.pdf, out/numbers.json.
"""

import csv
import json
import math
import os
import statistics as st
import subprocess
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
RUNS = Path(os.environ.get("UCMD_RUNS", Path.home() / "ucmd-runs"))
STUDIES = Path(os.environ.get("UCMD_STUDIES", ROOT / "studies"))
OUT = HERE / "out"
OUT.mkdir(exist_ok=True)


def jl(p):
    return json.loads(Path(p).read_text())


G = jl(ROOT / "docs/research/summary/literature.json")["entries"]["gruber2026_table1_dcw_mass_action"]["value"]
_full = G["full_dataset"]
DCW = {"A_text": _full["DCW_gamma2"]["A_text"][0], "alpha_text": _full["DCW_gamma2"]["alpha_text"][0],
       "gamma": _full["DCW_gamma2"]["gamma"]}
MA = {"Ka_L_per_mol": _full["mass_action"]["Ka_L_mol"][0], "Ka_err": _full["mass_action"]["Ka_L_mol"][1]}
TS = [-20, 0, 25, 45]
W = [0, 25, 45]
R_GAS = 8.314462618e-3  # kJ mol-1 K-1, CODATA 2018

# ---------------------------------------------------------------- measured (Gruber 2026 SI1, 1 M)
exp, eta_all = {}, {}
for r in csv.reader(
    line
    for line in (ROOT.parent / "Lit/Gruber_2026_J._Electrochem._Soc._173_120518_SI1.csv").read_text().splitlines()
    if line and not line.startswith("#")
):
    if r[0] == "T_degC" or float(r[1]) != 1.0:
        continue
    eta_all[int(float(r[0]))] = float(r[2])
    if r[5]:
        exp[int(float(r[0]))] = {"eta": float(r[2]), "rho": float(r[3]), "sig": float(r[5])}

# ---------------------------------------------------------------- model M1: transport, seeds per temperature
NVT1 = RUNS / "2026-12-13_gruber-vc-nvt-Tscan-M1/result"
NVT2 = RUNS / "2026-12-16_gruber-vc-nvt-T0T45-b/result"
REF25 = [(STUDIES / a / "result", f"s{i}{b}") for a, b in (("2026-12-03_gruber-vc-nvt-25C", ""),
                                                            ("2026-12-04_gruber-vc-nvt-25C-b", "_b")) for i in (1, 2, 3)]


def seeds(t):
    """(result folder, tag) of every 20 ns run at temperature t that has a transport result."""
    if t == 25:
        return REF25
    tag = {-20: "Tm20", 0: "T0", 45: "T45"}[t]
    out = [(NVT1, tag)] + [(NVT2, f"{tag}_s{i}") for i in (2, 3)]
    return [(d, g) for d, g in out if (d / f"transport_{g}_formal.txt").exists()
            and (d / f"transport_{g}_formal.txt").stat().st_size]


def transport(d, g, q="formal"):
    return jl(d / (f"transport_{g}_{q}.txt"))


KEYS = ["D_Li_m2_per_s", "D_PF6_m2_per_s", "D_EC_m2_per_s", "D_DMC_m2_per_s", "D_EMC_m2_per_s", "kappa_S_per_m",
        "kappa_NE_S_per_m", "t_plus_COM", "t_plus_SOL", "ionicity"]


def agg(vals):
    """vals: list of (mean, block SEM). Several runs: mean ± SE over runs; one run: its block SEM."""
    if len(vals) == 1:
        return vals[0]
    m = [v[0] for v in vals]
    return st.mean(m), st.stdev(m) / math.sqrt(len(m))


SEEDS = {t: seeds(t) for t in TS}
NRUN = {t: len(SEEDS[t]) for t in TS}
md = {t: {k: agg([(transport(d, g)[k]["mean"], transport(d, g)[k]["sem"]) for d, g in SEEDS[t]]) for k in KEYS}
      for t in TS}
per_run = {t: {k: [transport(d, g)[k]["mean"] for d, g in SEEDS[t]] for k in ("D_Li_m2_per_s", "kappa_S_per_m")}
           for t in TS}
c_md = transport(*REF25[0])["_meta"]["frames"]["c_e_mol_per_L"]


def structure(d, g):
    if d in (NVT1, NVT2):
        return jl(d / f"structure_{g}.json")
    return jl(d / f"structure_{g.replace('_b', '_b')}.json") if (d / f"structure_{g}.json").exists() else None


def free_li(doc):
    return doc["clusters"]["compositions"]["1:0"]["cation_fraction"]["mean"]


free, vol = {}, {}
for t in TS:
    docs = [s for s in (structure(d, g) for d, g in SEEDS[t]) if s]
    free[t] = st.mean(free_li(s) for s in docs)
    vol[t] = st.mean(s["volume_nm3"] for s in docs)
msd = jl(ROOT / "docs/research/summary_261215/data/msd.json")
free_late_m20 = st.mean(msd["NVT20 -20"]["free_blocks"][5:])
free_eff = {**free, -20: free_late_m20}

# ---------------------------------------------------------------- density (NPT, 12 December) and NVT pressure
scan = {}
for e in jl(RUNS / "2026-12-12_gruber-vc-Tscan-M1/result/summary.json"):
    scan.setdefault(int(e["T_C"]), []).append(e)
rho = {t: st.mean(e["rho_md"] for e in scan[t]) for t in TS}
drho = {t: 100 * (rho[t] / exp[t]["rho"] - 1) for t in TS}
alpha_md = -np.polyfit([t + 273.15 for t in TS], np.log([rho[t] for t in TS]), 1)[0]
alpha_ex = -np.polyfit([t + 273.15 for t in TS], np.log([exp[t]["rho"] for t in TS]), 1)[0]


def thermo_pressure(path):
    rows = [ln.split("\t") for ln in path.read_text().splitlines() if ln and ln[0] != "#"]
    p = [float(r[7]) for r in rows if float(r[1]) > 500]
    n = len(p)
    b = [st.mean(p[k * n // 10:(k + 1) * n // 10]) for k in range(10)]
    return st.mean(p), st.stdev(b) / math.sqrt(10)


press = {}
for base in ("2026-12-13_gruber-vc-nvt-Tscan-M1", "2026-12-16_gruber-vc-nvt-T0T45-b"):
    for f in sorted((RUNS / base / "runs").glob("*/*/out/thermo.tsv")):
        press[f.parts[-4]] = thermo_pressure(f)

# ---------------------------------------------------------------- viscosity (Green–Kubo, 3 runs per T)
# The study's README §4 leaves out a run that fails the T_com check. Its first result file (UCMD_RUNS/.../viscosity.json
# of 2026-12-20) did not (#119); this one is V-1's fixed analysis on the same runs.
VIS = jl(ROOT / "studies/2026-12-16_gruber-vc-viscosity-gk-T/result/viscosity_t_com_gated.json")
VIS_FIRST = jl(RUNS / "2026-12-16_gruber-vc-viscosity-gk-T/result/viscosity.json")  # quoted only as superseded
eta = {t: (VIS[f"T{t}"]["eta_mPa_s"], VIS[f"T{t}"]["eta_sd_mPa_s"]) for t in W}
# valid: not a lower bound, and every run that entered passed the T_com check (left-out runs are in excluded_runs)
vis_used = {t: set(VIS[f"T{t}"]["runs_used"]) for t in W}
vis_ok = {t: (not VIS[f"T{t}"]["lower_bound"]) and all(r["ok"] for r in VIS[f"T{t}"]["T_com"] if r["run"] in vis_used[t])
          for t in W}
vis_checks = [(t, r) for t in W for r in VIS[f"T{t}"]["T_com"]]
vis_left = [(t, r) for t, r in vis_checks if not r["ok"]]


def vis_left_txt():
    """'T25_s2 (0.54 K below T₀, 2.4 SE)' for every run that failed the T_com check."""
    out = []
    for t, r in vis_left:
        if r["T_com_K"] is None:
            out.append(f"{r['run']} (not checked)")
            continue
        d = r["T_com_K"] - VIS[f"T{t}"]["T_K"]
        out.append(f"{r['run']} ({abs(d):.2f} K {'below' if d < 0 else 'above'} T₀, {abs(d) / r['se_K']:.1f} SE)")
    return ", ".join(out)

# Walden test as fixed in the viscosity study README §4: r_eta = eta_md/eta_exp against r_sig = sig_exp/kappa_md
# (collective, formal charges); within 2 sigma: explained; 2-sigma interval wider than ±40 % of r_sig: not decisive.
walden = {}
for t in W:
    r_e, dr_e = eta[t][0] / exp[t]["eta"], eta[t][1] / exp[t]["eta"]
    k, dk = md[t]["kappa_S_per_m"]
    r_s = exp[t]["sig"] / 10 / k
    dr_s = r_s * dk / k
    s2 = math.hypot(dr_e, dr_s)
    verdict = ("not decisive" if 2 * s2 > 0.4 * r_s else "explained by viscosity" if abs(r_e - r_s) < 2 * s2
               else "ions slower than the viscosity explains" if r_s > r_e else "ions faster than the viscosity implies")
    walden[t] = {"r_eta": (r_e, dr_e), "r_sig": (r_s, dr_s), "diff_sigma": (r_s - r_e) / s2, "verdict": verdict}


def dcw(c, e, rho_):
    """Gruber's density-corrected Walden relation, S/m."""
    return 10 ** (DCW["A_text"] + DCW["alpha_text"] * math.log10(c / e) + DCW["gamma"] * math.log10(rho_)) / 10


k_dcw = {t: dcw(c_md, eta[t][0], rho[t]) for t in W}

# ---------------------------------------------------------------- activation energies over 0–45 °C
rng = np.random.default_rng(20261220)


def ea(ts, y):
    return float(-np.polyfit([1 / (t + 273.15) for t in ts], np.log(y), 1)[0] * R_GAS)


def ea_err(ts, pairs):
    m = np.array([p[0] for p in pairs])
    s = np.array([p[1] for p in pairs]) / m
    return ea(ts, m), float(np.std([ea(ts, m * np.exp(s * rng.standard_normal(len(m)))) for _ in range(4000)]))


EA = {
    "Li⁺ diffusion": ea_err(W, [md[t]["D_Li_m2_per_s"] for t in W]),
    "PF₆⁻ diffusion": ea_err(W, [md[t]["D_PF6_m2_per_s"] for t in W]),
    "EC diffusion": ea_err(W, [md[t]["D_EC_m2_per_s"] for t in W]),
    "Nernst–Einstein conductivity": ea_err(W, [md[t]["kappa_NE_S_per_m"] for t in W]),
    "collective conductivity": ea_err(W, [md[t]["kappa_S_per_m"] for t in W]),
    "fluidity 1/η": ea_err(W, [(1 / eta[t][0], eta[t][1] / eta[t][0] ** 2) for t in W]),
}
EAX = {"conductivity": ea(W, [exp[t]["sig"] for t in W]), "fluidity 1/η": ea(W, [1 / exp[t]["eta"] for t in W])}
# README §4 of the viscosity study: E_a(1/η, model) within 2σ of E_a(κ_NE, model) → the steep T dependence is viscosity
ea_vis, dea_vis = EA["fluidity 1/η"]
ea_ne, dea_ne = EA["Nernst–Einstein conductivity"]
ea_same = abs(ea_vis - ea_ne) < 2 * math.hypot(dea_vis, dea_ne)

# ---------------------------------------------------------------- ion pairing as a mass-action constant


def ka_of(a):
    return (1 - a) / (a * a * c_md)


ka = {t: ka_of(free_eff[t]) for t in TS}

# ---------------------------------------------------------------- Stefan–Maxwell (Li⁺, PF₆⁻, solvent as one species)
POOL = STUDIES / "2026-12-03_gruber-vc-nvt-25C/pool_stefan_maxwell.py"
sm = {25: jl(STUDIES / "2026-12-03_gruber-vc-nvt-25C/result/stefan_maxwell_pooled.json")}
sm_n = {25: len(sm[25]["segments"])}
for t in (0, 45):
    files = [d / f"stefan_maxwell_{g}.json" for d, g in SEEDS[t]]
    out = OUT / f"stefan_maxwell_pooled_{t}.json"
    subprocess.run([sys.executable, str(POOL), str(out), *map(str, files), "--volume-nm3", f"{vol[t]:.4f}"],
                   check=True, stdout=subprocess.DEVNULL)
    sm[t], sm_n[t] = jl(out), len(files)

# ---------------------------------------------------------------- Li⁺–VC in the gas phase
qm_vc = jl(ROOT / "tools/qm/results/li_binding_mp2_aug-cc-pvtz_vc.json")[0]
ff_vc = {z: jl(RUNS / f"2026-12-17_li-vc-binding/ff_q{z}.json") for z in ("0.75", "1.0")}
ff_vc = {z: (v[0] if isinstance(v, list) else v) for z, v in ff_vc.items()}

# ---------------------------------------------------------------- the long -20 °C run (progress only)
long_thermo = sorted((RUNS / "2026-12-16_gruber-vc-nvt-Tm20-long/runs").glob("*/*/out/thermo.tsv"))
long_ns = (float(long_thermo[0].read_text().rstrip().rsplit("\n", 1)[-1].split("\t")[1]) / 1000) if long_thermo else 0.0

# ---------------------------------------------------------------- MSD slope at -20 °C (as summary_261215)
q = np.array(msd["NVT20 -20"]["lag_ps"])
y = np.array(msd["NVT20 -20"]["Li"])
sel = (q >= 380) & (q <= 1960)
beta_m20 = float(np.polyfit(np.log(q[sel]), np.log(y[sel]), 1)[0])

numbers = {"md": md, "nrun": NRUN, "free": free, "free_late_m20": free_late_m20, "rho": rho, "drho": drho, "alpha": (alpha_md, alpha_ex),
               "press": {k: list(v) for k, v in press.items()}, "eta": eta, "vis_ok": vis_ok,
               "vis_left": [r["run"] for _, r in vis_left], "vis_segments": {t: VIS[f"T{t}"]["segments"] for t in W}, "walden": walden, "k_dcw": k_dcw, "EA": EA,
               "EAX": EAX, "ea_same": ea_same, "ka": ka, "sm": {t: v["pairs"] for t, v in sm.items()}, "sm_n": sm_n,
               "long_ns": long_ns, "beta_m20": beta_m20, "c_md": c_md, "vol": vol}
(OUT / "numbers.json").write_text(json.dumps(numbers, indent=1, default=float))

# ================================================================ figures
INK, MUT, GRID = "#191919", "#666666", "#e4e4e4"
BLUE, ORANGE, AQUA = "#2a78d6", "#eb6834", "#1fa39a"


def svg(w, h, body):
    return (f'<svg viewBox="0 0 {w} {h}" width="100%" xmlns="http://www.w3.org/2000/svg" '
            f'font-family="DejaVu Sans, sans-serif" font-size="10" fill="{MUT}">' + "".join(body) + "</svg>")


def axes(w, h, L, R, T, B, xt, yt, X, Y, xl, yl):
    b = [f'<line x1="{L}" x2="{w-R}" y1="{Y(v):.1f}" y2="{Y(v):.1f}" stroke="{GRID}"/>'
         f'<text x="{L-6}" y="{Y(v)+3.5:.1f}" text-anchor="end">{s}</text>' for v, s in yt]
    b += [f'<text x="{X(v):.1f}" y="{h-B+15}" text-anchor="middle">{s}</text>' for v, s in xt]
    b += [f'<line x1="{L}" x2="{w-R}" y1="{h-B}" y2="{h-B}" stroke="#999"/>',
          f'<text x="{(L+w-R)/2}" y="{h-4}" text-anchor="middle">{xl}</text>',
          f'<text x="11" y="{(T+h-B)/2}" transform="rotate(-90 11 {(T+h-B)/2})" text-anchor="middle">{yl}</text>']
    return b


def series(X, Y, pts, col, name, dy, hollow=lambda t: False, line=True):
    g = []
    if line:
        g.append(f'<polyline points="{" ".join(f"{X(t):.1f},{Y(v):.1f}" for t, v, _ in pts)}" fill="none" '
                 f'stroke="{col}" stroke-width="2"/>')
    for t, v, e in pts:
        if e:
            g.append(f'<line x1="{X(t):.1f}" x2="{X(t):.1f}" y1="{Y(v+e):.1f}" y2="{Y(max(v-e, 1e-9)):.1f}" '
                     f'stroke="{col}" stroke-width="1.5"/>')
        h = hollow(t)
        g.append(f'<circle cx="{X(t):.1f}" cy="{Y(v):.1f}" r="4" fill="{"#fff" if h else col}" '
                 f'stroke="{col if h else "#fff"}" stroke-width="{2 if h else 1.2}"/>')
    t, v, _ = pts[-1]
    g.append(f'<text x="{X(t)+12:.1f}" y="{Y(v)+3.5+dy:.1f}" fill="{INK}">{name}</text>')
    return g


W1, H1, L, R, T, B = 620, 240, 52, 175, 12, 36
X = lambda t: L + 18 + (t + 20) / 65 * (W1 - L - R - 36)
lg = lambda lo, hi: (lambda v: T + (math.log10(hi) - math.log10(v)) / (math.log10(hi) - math.log10(lo)) * (H1 - T - B))
tl = [(t, f"{t} °C".replace("-", "−")) for t in TS]

Y1 = lg(0.1, 20)
g = axes(W1, H1, L, R, T, B, tl, [(v, str(v)) for v in (.1, .3, 1, 3, 10)], X, Y1, "temperature",
         "conductivity / mS cm⁻¹ (log)")
g += series(X, Y1, [(t, exp[t]["sig"], 0) for t in TS], INK, "measured", -5)
g += series(X, Y1, [(t, *(10 * v for v in md[t]["kappa_NE_S_per_m"])) for t in TS], BLUE, "M1, Nernst–Einstein", 6,
            hollow=lambda t: t == -20)
g += series(X, Y1, [(t, *(10 * v for v in md[t]["kappa_S_per_m"])) for t in TS], ORANGE, "M1, collective", 6,
            hollow=lambda t: t == -20)
g.append(f'<text x="{X(-20)+10:.1f}" y="{Y1(.115):.1f}">hollow: not yet diffusive</text>')
FIG_K = svg(W1, H1, g)

Y2 = lg(1, 30)
g = axes(W1, H1, L, R, T, B, tl, [(v, str(v)) for v in (1, 2, 5, 10, 20)], X, Y2, "temperature",
         "viscosity / mPa s (log)")
g += series(X, Y2, [(t, eta_all[t], 0) for t in sorted(eta_all) if -20 <= t <= 45 and t % 5 == 0][::1], INK,
            "measured", 0)
g += series(X, Y2, [(t, *eta[t]) for t in W], ORANGE, "M1, Green–Kubo", 0)
FIG_ETA = svg(W1, H1, g)

Y3 = lambda v: T + (6 - v) / 6 * (H1 - T - B)
g = axes(W1, H1, L, R, T, B, [(t, f"{t} °C") for t in W], [(v, f"{v:g}") for v in range(7)], X, Y3, "temperature",
         "factor by which the model is off")
g.append(f'<line x1="{L}" x2="{W1-R}" y1="{Y3(1):.1f}" y2="{Y3(1):.1f}" stroke="#999" stroke-dasharray="4 3"/>')
g += series(X, Y3, [(t + 1.2, *walden[t]["r_eta"]) for t in W], ORANGE, "viscosity too high by", -4)
g += series(X, Y3, [(t - 1.2, *walden[t]["r_sig"]) for t in W], BLUE, "conductivity too low by", 8)
FIG_W = svg(W1, H1, g)

# ================================================================ text helpers and tables


def n(t):
    return str(t).replace("-", "−")


def pm(v, p, s=1):
    return f"{v[0]*s:.{p}f} ± {v[1]*s:.{p}f}".replace("-", "−")


def sg(v, p=2):
    return f"{v:+.{p}f}".replace("-", "−")


def fr(pair):
    c, (lo, hi) = pair["inv_D_central_s_per_m2"] / 1e9, [x / 1e9 for x in pair["inv_D_16_84"]]
    mark = " ✓" if pair["friction_resolved"] else ""
    return f"{c:.0f} [{lo:.0f}, {hi:.0f}]{mark}".replace("-", "−")


nr = lambda t: f"{NRUN[t]}" if t != 25 else "6"
R_ne = {t: 10 * md[t]["kappa_NE_S_per_m"][0] / exp[t]["sig"] for t in TS}
R_k = {t: 10 * md[t]["kappa_S_per_m"][0] / exp[t]["sig"] for t in TS}

rows_t = "".join(
    f"<tr><td>{n(t)}</td><td>{nr(t)}</td><td>{pm(md[t]['D_Li_m2_per_s'], 2, 1e11)}</td>"
    f"<td>{pm(md[t]['D_PF6_m2_per_s'], 2, 1e11)}</td><td>{pm(md[t]['kappa_NE_S_per_m'], 2, 10)}</td>"
    f"<td>{pm(md[t]['kappa_S_per_m'], 2, 10)}</td><td>{exp[t]['sig']:.2f}</td><td>{R_k[t]:.2f}</td>"
    f"<td>{free_eff[t]:.2f}</td></tr>" for t in TS)
rows_rho = "".join(f"<tr><td>{n(t)}</td><td>{rho[t]:.4f}</td><td>{exp[t]['rho']:.4f}</td><td>{sg(drho[t])}</td></tr>"
                   for t in TS)
rows_eta = "".join(
    f"<tr><td>{t}</td><td>{pm(eta[t], 1)}</td><td>{exp[t]['eta']:.2f}</td><td>{pm(walden[t]['r_eta'], 1)}</td>"
    f"<td>{pm(walden[t]['r_sig'], 1)}</td><td>{sg(walden[t]['diff_sigma'], 1)}</td><td>{walden[t]['verdict']}</td>"
    f"<td>{10*k_dcw[t]:.1f}</td><td>{pm(md[t]['kappa_S_per_m'], 1, 10)}</td></tr>" for t in W)
rows_ea = "".join(f"<tr><td>{k}, M1</td><td>{v[0]:.1f} ± {v[1]:.1f}</td></tr>" for k, v in EA.items())
rows_ea += "".join(f"<tr><td>{k}, measured</td><td>{v:.1f}</td></tr>" for k, v in EAX.items())
rows_sm = "".join(
    (f"<tr><td>{n(t)}</td><td>{sm_n[t]}</td><td>{fr(sm[t]['pairs']['Li-PF6'])}</td>"
     f"<td>{fr(sm[t]['pairs']['Li-solvent'])}</td><td>{fr(sm[t]['pairs']['PF6-solvent'])}</td>" if t in sm else
     f"<tr><td>{n(t)}</td><td>{NRUN[t]}</td><td colspan='3' style='text-align:center'>not computed: not yet diffusive</td>")
    + f"<td>{pm(md[t]['t_plus_SOL'], 2)}</td><td>{pm(md[t]['t_plus_COM'], 2)}</td></tr>" for t in TS)
pn = {"gruber_vc_Tm20": "−20 °C", "gruber_vc_T0": "0 °C", "gruber_vc_T45": "45 °C", "gruber_vc_T0_s2": "0 °C, run 2",
      "gruber_vc_T0_s3": "0 °C, run 3", "gruber_vc_T45_s2": "45 °C, run 2", "gruber_vc_T45_s3": "45 °C, run 3"}
press_txt = ", ".join(f"{pn.get(k, k)} {pm(v, 0)}" for k, v in press.items())
pmax = max(abs(v[0]) for v in press.values())
n0, n45 = NRUN[0], NRUN[45]
spread = {t: 100 * st.stdev(per_run[t]["kappa_S_per_m"]) / st.mean(per_run[t]["kappa_S_per_m"]) for t in (0, 25, 45)
          if len(per_run[t]["kappa_S_per_m"]) > 1}
w0, w25, w45 = walden[0], walden[25], walden[45]
n_vis, n_left = len(vis_checks), len(vis_left)
seg_txt = ", ".join(f"the {t} °C value rests on {VIS[f'T{t}']['segments']} segments"
                    for t in sorted({t for t, _ in vis_left}))
vis_caption = (f"All {n_vis} runs meet the temperature criterion" if not n_left else
               f"{n_vis - n_left} of {n_vis} runs meet the temperature criterion (T_com within 2 SE or 0.5 K of T₀); "
               f"{vis_left_txt()} {'is' if n_left == 1 else 'are'} left out, as the study README fixed before the runs, "
               f"so {seg_txt}")
if n_left:
    vis_caption += ("; the first build of this summary (2026-12-20) averaged all runs, including the left-out one ("
                    + ", ".join(f"{t} °C: {pm((VIS_FIRST[f'T{t}']['eta_mPa_s'], VIS_FIRST[f'T{t}']['eta_sd_mPa_s']), 1)} "
                                "mPa s" for t in sorted({t for t, _ in vis_left})) + "; #119)")
vis_caption += (". In all three fits the slow decay time is shorter than the cut-off, so no value is a lower bound."
                if not any(VIS[f"T{t}"]["lower_bound"] for t in W) else
                ". Lower bounds (slow decay time at the cut-off): "
                + ", ".join(f"{t} °C" for t in W if VIS[f"T{t}"]["lower_bound"]) + ".")
thermostat_txt = ("The temperature of the molecular centres matches the target within 0.5 K in every transport run where "
                  "it was checked (−20, 0, 45 °C). "
                  + (f"All {n_vis} viscosity runs meet the criterion of 2 SE or 0.5 K." if not n_left else
                     f"Of the {n_vis} viscosity runs, {n_vis - n_left} meet the criterion of 2 SE or 0.5 K; "
                     f"{vis_left_txt()} {'misses' if n_left == 1 else 'miss'} it and {'is' if n_left == 1 else 'are'} "
                     "left out of the viscosity."))
qm_e, ff75, ff10 = (n(round(x)) for x in (qm_vc["e_bind_kjmol"], ff_vc["0.75"]["e_bind_kjmol"], ff_vc["1.0"]["e_bind_kjmol"]))

CSS = f"""
@page {{ size:A4; margin:13mm 15mm 12mm; }}
body {{ font:9.1pt/1.4 "DejaVu Sans",sans-serif; color:{INK}; margin:0; }}
h1 {{ font-size:16pt; line-height:1.25; margin:0 0 2mm; }} h2 {{ font-size:11.5pt; margin:4.5mm 0 1.2mm; break-after:avoid; }}
p {{ margin:0 0 2.2mm; }} .sub, figcaption, .note {{ color:{MUT}; font-size:8.3pt; }}
table {{ width:100%; border-collapse:collapse; font-size:8.2pt; margin:1.5mm 0; break-inside:avoid; }}
th,td {{ border-bottom:1px solid {GRID}; padding:1.1mm 1.2mm; text-align:right; font-variant-numeric:tabular-nums; vertical-align:bottom; }}
td {{ white-space:nowrap; }} table.t td {{ white-space:normal; }}
th {{ color:{MUT}; font-weight:600; font-size:7.6pt; }} th:first-child,td:first-child, table.t td, table.t th {{ text-align:left; }}
table.t td {{ vertical-align:top; }} figure {{ margin:3mm 0; break-inside:avoid; }} ul {{ margin:0 0 2mm; padding-left:5mm; }}
li {{ margin-bottom:1.3mm; }} .ok {{ color:#1b7a3a; font-weight:600; }} .no {{ color:#b3261e; font-weight:600; }}
.part {{ color:#9a6700; font-weight:600; }}
"""

score = [
    ("Density ρ(T)", (f"within {max(abs(v) for v in drho.values()):.1f} % from −20 to 45 °C; expansivity "
     f"{alpha_md*1e4:.2f} against {alpha_ex*1e4:.2f} × 10⁻⁴ K⁻¹"), "ok", "describes"),
    ("Pressure", (f"set to 1 bar in the NPT runs; the NVT runs at the NPT volume read |p| ≤ {pmax:.0f} bar, as consistent "
     "as the NPT volume itself. No equation of state beyond 1 bar was computed."), "part", "consistent, not tested"),
    ("Viscosity η(T)", (f"{w45['r_eta'][0]:.1f}× too high at 45 °C, {w25['r_eta'][0]:.1f}× at 25 °C, "
     f"{w0['r_eta'][0]:.1f}× at 0 °C"), "no", "too viscous, worse in the cold"),
    ("Conductivity σ(T)", (f"{R_k[45]:.2f}, {R_k[25]:.2f} and {R_k[0]:.2f} of the measured value at 45, 25 and 0 °C; "
     f"activation energy {EA['collective conductivity'][0]:.0f} against {EAX['conductivity']:.0f} kJ/mol"),
     "no", "too low, too steep"),
    ("Li⁺ transference number t₊", (f"{pm(md[0]['t_plus_SOL'], 2)}, {pm(md[25]['t_plus_SOL'], 2)} and "
     f"{pm(md[45]['t_plus_SOL'], 2)} at 0, 25 and 45 °C (solvent frame): errors of 20–40 %; no measured value in "
     "Gruber 2026"), "part", "noisy, nothing to compare with"),
    ("Thermodynamic factor (TDF)", ("not computed for this electrolyte. The tool exists (ucmd-analyze tdf) and refuses "
     "runs shorter than the slowest density mode."), "no", "missing"),
    ("Stefan–Maxwell Đ_ij", ("both ion–solvent frictions resolved at 0, 25 and 45 °C; Li⁺–PF₆⁻ unresolved at 25 °C "
     "with six segments and only indicative at 0 and 45 °C (three runs); see the table below"), "part", "partly resolved"),
    ("Ion pairing", (f"free Li⁺ {free_eff[45]:.2f} → {free_eff[0]:.2f} from 45 to 0 °C; pairing grows with temperature; "
     f"as a mass-action constant {ka[25]:.2f} L/mol at 25 °C against Gruber's fitted {MA['Ka_L_per_mol']:.2f}"),
     "part", "plausible, not measured"),
]
rows_score = "".join(f'<tr><td>{a}</td><td>{b}</td><td class="{c}">{d}</td></tr>' for a, b, c, d in score)

html = f"""<!doctype html><html lang="en"><head><meta charset="utf-8"><title>Gruber electrolyte: state of 20 December 2026</title>
<style>{CSS}</style></head><body>
<h1>The fixed-charge model gets the density right; its liquid is too viscous, and that explains most of the low
conductivity</h1>
<p class="sub">1 M LiPF₆ in EC:DMC:EMC 30:35:35 vol % + 1.5 wt % VC (Gruber et al. 2026). State of 20 December 2026,
preliminary. Extends the summary of 15 December, which has the details of the diffusion analysis.</p>
<ul>
<li><b>Density</b> agrees within {max(abs(v) for v in drho.values()):.1f} % from −20 to 45 °C.</li>
<li><b>Viscosity</b> is now known at three temperatures: {w45['r_eta'][0]:.1f}, {w25['r_eta'][0]:.1f} and
{w0['r_eta'][0]:.1f} times the measured value at 45, 25 and 0 °C. The model's liquid is too viscous, and more so in the
cold.</li>
<li><b>Conductivity</b> is too low by {w45['r_sig'][0]:.1f}, {w25['r_sig'][0]:.1f} and {w0['r_sig'][0]:.1f} times at 45,
25 and 0 °C, so at every temperature the viscosity is off by at least as much. The test fixed before the runs reads
"{walden[45]['verdict']}" at 45 °C and "{walden[25]['verdict']}" at 25 and 0 °C, where the error bars are too wide.</li>
<li><b>Temperature dependence:</b> the model's fluidity has an activation energy of {ea_vis:.0f} ± {dea_vis:.0f} kJ/mol,
its Nernst–Einstein conductivity {ea_ne:.0f} ± {dea_ne:.0f}; measured are {EAX['fluidity 1/η']:.0f} and
{EAX['conductivity']:.0f}. {"Within errors the steep temperature dependence is a viscosity effect." if ea_same else "The two differ by more than 2σ, so the viscosity alone does not account for the temperature dependence."}</li>
<li><b>Transference number, Stefan–Maxwell coefficients and thermodynamic factor</b> are only partly there: t₊ has
errors of 20–40 %, the Li⁺–PF₆⁻ friction is not reliably resolved at any temperature, and the TDF was not computed.</li>
<li><b>The polarizable route</b> is decided but has not produced an electrolyte run yet: the first run is the R1 model
at 1 M and 25 °C, after the neat-liquid gate C0 and the review of R1.</li>
</ul>

<h2>The models</h2>
<table class="t"><tr><th style="width:12%">Model</th><th>What it is</th><th style="width:26%">State</th></tr>
<tr><td>M1</td><td>Fixed charges, OPLS-AA. EC from Caleman et al. 2012; DMC, EMC and VC from LigParGen; Li⁺ from Jensen and
Jorgensen 2006; PF₆⁻ from CL&amp;P. Ion charges scaled by ζ = 0.75 to mimic electronic screening. Box: 91 LiPF₆, 374 EC,
345 DMC, 281 EMC, 19 VC (12 975 atoms, {c_md:.2f} M). 1 fs, cutoff 1.4 nm, PME. The control model: every result in this
summary is M1.</td><td>Runs at −20, 0, 25, 45 °C; density, transport, viscosity, structure</td></tr>
<tr><td>R0</td><td>The published polarizable OPLS&amp;Pol model (Drude particles, Thole screening; Wang and Wu 2026) for EC,
EMC, DMC, Li⁺ and PF₆⁻. It has no VC, so it cannot model the full Gruber mixture.</td><td>Engine and GPU bridge validated
(Drude forces, NPT, pressure tensor); neat-liquid gate C0 not run yet</td></tr>
<tr><td>R1</td><td>Our polarizable model from quantum chemistry (ADR 0027, accepted 19 December): RESP charges, molecular
polarizabilities and LJ terms from Psi4, the same functional form as R0, VC included. Li⁺ gets a Drude particle
(α = 0.0290 Å³) and Dang's LJ.</td><td>QM inputs done for all molecules; two bands missed (q′ of EC and DMC, carbonyl α),
recorded; parameters not complete</td></tr></table>

<h2>What M1 describes of the project's target quantities</h2>
<table class="t"><tr><th style="width:21%">Quantity</th><th>M1 against Gruber 2026</th><th style="width:20%">Reading</th></tr>
{rows_score}</table>

<h2>Density</h2>
<table><tr><th>T / °C</th><th>ρ, M1 / g cm⁻³</th><th>ρ, measured</th><th>error / %</th></tr>{rows_rho}</table>
<p class="note">NPT runs of 2 ns (−20, 0, 45 °C) and 3 ns (25 °C, three seeds), Langevin with the Monte Carlo barostat
at 1.013 bar. Pure EMC is 2.8 % too dense in this model, so the agreement of the mixture may partly come from cancelling
errors. The NVT runs at the NPT volume read a mean pressure of {press_txt} bar.</p>

<h2>Viscosity from 0 to 45 °C, and the Walden test</h2>
<figure>{FIG_ETA}<figcaption>Shear viscosity at 1 M. M1: Green–Kubo from the pressure tensor, three runs per
temperature (2 ns at 0 °C, 1 ns otherwise); bars: standard deviation of the fit. {vis_caption}</figcaption></figure>
<figure>{FIG_W}<figcaption>If the model's ions are slow only because its liquid is too viscous, the two factors are
equal (Walden rule). Conductivity: collective, full charges. Bars: one standard error.</figcaption></figure>
<table><tr><th>T / °C</th><th>η, M1 / mPa s</th><th>η, measured</th><th>η too high by</th><th>σ too low by</th>
<th>difference / σ</th><th>reading (fixed before the runs)</th><th>Walden–Gruber κ / mS cm⁻¹</th><th>κ, M1</th></tr>{rows_eta}</table>
<p class="note">Readings as fixed in the README of 2026-12-16_gruber-vc-viscosity-gk-T before the runs: within 2σ,
"explained by viscosity"; a 2σ interval wider than ± 40 % of the conductivity factor, "not decisive". "Walden–Gruber κ" is
Gruber's density-corrected Walden relation evaluated with the model's own η and ρ. With the scaled ion charges the
model's conductivity is 0.56 times smaller, and the viscosity would then explain only part of the gap. The 0 and 45 °C
viscosity runs start from frames of one 20 ns run each, 5 ns apart, so their ion structures may be correlated.</p>

<h2>Conductivity and diffusion</h2>
<figure>{FIG_K}<figcaption>Conductivity at 1 M, full ionic charges. Nernst–Einstein assumes independent ions; the
collective value includes their correlations and is the one to compare with experiment. Bars: standard errors.</figcaption></figure>
<table><tr><th>T / °C</th><th>runs</th><th>D(Li⁺)</th><th>D(PF₆⁻)</th><th>Nernst–Einstein</th><th>collective</th>
<th>measured</th><th>collective ÷ measured</th><th>free Li⁺</th></tr>{rows_t}</table>
<p class="note">D in 10⁻¹¹ m²/s, conductivities in mS/cm. Each run is 20 ns NVT, analysed after 0.5 ns. With several runs:
mean ± standard error over runs; one run: ± error from five blocks, which understates the scatter. Run-to-run spread of
the collective conductivity: {", ".join(f"{s:.0f} % at {t} °C" for t, s in spread.items())}. At −20 °C the Li⁺ MSD slope
is {beta_m20:.2f} in the fit window, not 1: those values are upper limits. The second and third runs at 0 and 45 °C have
no temperature check of their own (no velocities stored); they use the thermostat setting of run 1, which passed.</p>
<table><tr><th>Activation energy over 0–45 °C</th><th>kJ mol⁻¹</th></tr>{rows_ea}</table>

<h2>Ion pairing</h2>
<p>The free Li⁺ fraction rises on cooling: {free_eff[45]:.2f} at 45 °C, {free_eff[25]:.2f} at 25 °C, {free_eff[0]:.2f} at
0 °C and about {free_eff[-20]:.2f} at −20 °C (second half of the run). Read as a mass-action constant this gives
{ka[45]:.2f}, {ka[25]:.2f} and {ka[0]:.2f} L/mol at 45, 25 and 0 °C. Gruber et al. fit one constant for all
temperatures, {MA['Ka_L_per_mol']:.3f} ± {MA['Ka_err']:.3f} L/mol (full data set; verified against the paper, #84). Their constant is a fit parameter, not a
measured population, so this compares two models. Pairing that weakens in the cold cannot explain the low conductivity in
the cold.</p>

<h2>Transference number and Stefan–Maxwell coefficients</h2>
<table><tr><th>T / °C</th><th>runs</th><th>Li⁺–PF₆⁻</th><th>Li⁺–solvent</th><th>PF₆⁻–solvent</th><th>t₊, solvent frame</th>
<th>t₊, centre of mass</th></tr>{rows_sm}</table>
<p class="note">Friction 1/Đ_ij in 10⁹ s/m², solvent molecules as one species: central value [16–84 % bootstrap interval
over runs]. ✓ marks a resolved friction (interval above zero); only there is Đ = 1/friction meaningful. Pooled at the level
of the Onsager matrix (pool_stefan_maxwell.py). The bootstrap over two or three runs is coarse. t₊ does not depend on the
charge scaling.</p>
<p>The two ion–solvent frictions are resolved at 0, 25 and 45 °C. The Li⁺–PF₆⁻ friction is not: at 25 °C, with six
segments, its interval includes zero, and the formally resolved values at 0 and 45 °C rest on three runs, whose bootstrap
has only ten distinct resamples and understates the uncertainty. Treat them as indicative. t₊ scatters between runs by more
than its block errors.</p>

<h2>Checks on the model</h2>
<ul>
<li><b>Reproducibility (#83).</b> Three new seeds of the related EC:EMC box (20 °C, 10 ns) reproduce D of Li⁺, PF₆⁻ and EC
within two combined standard errors; EMC differs by +6.0 % (2.7 SE). A standard error from three runs is itself uncertain
by about 50 %, so the campaign will report every replica, not only means.</li>
<li><b>Li⁺–VC in the gas phase.</b> MP2/aug-cc-pVTZ gives a binding energy of {qm_e} kJ/mol at the carbonyl oxygen; the
M1 force field gives {ff75} kJ/mol with the scaled charges and {ff10} kJ/mol with full charges. A fixed-charge model
lacks the induction that dominates an isolated ion–molecule pair, so this gap is expected and is the reason for the
polarizable route; it is not a condensed-phase error by itself.</li>
<li><b>Thermostat.</b> {thermostat_txt}</li>
</ul>

<h2>Decisions of 19 December</h2>
<ul>
<li>ADR 0027 accepted as amended: the polarizable model is derived from quantum chemistry first (R1).</li>
<li>ADR 0028 and spec 0.2.1: a barostat never changes a core–Drude vector.</li>
<li>Drude production runs in HIP double precision; mixed precision only after an ADR and a statistical comparison. The
diagnosis so far: 99–100 % of the mixed-precision energy deviation is in PME direct space, not in the Drude terms; the GPU
part is queued.</li>
<li>The Gruber campaign commits only to its anchor point, R1 at 1 M and 25 °C (about 15 GPU days in double). Set A with
controls would cost about 270 GPU days in double, so the rest is decided after the anchor.</li>
<li>Neat-liquid gate C0 fixed (criteria, EC at 25 °C as an extra); start state of C1 the minimized fixed-charge twin; R1
choices fixed (#76).</li>
</ul>

<h2>Running and next</h2>
<ul>
<li><b>Running:</b> 100 ns at −20 °C to reach normal diffusion ({long_ns:.1f} ns done on 20 December); the Li⁺(EC)ₙ(EMC)₄₋ₙ
cluster reference energies for R1 (CPU, days); the Drude precision test on the GPU is queued.</li>
<li><b>Next for M1:</b> the TDF from long runs; whether more runs for t₊ are worth the GPU time is open, since the
polarizable model is the route the project chose.</li>
<li><b>Next for the polarizable route:</b> C0 on neat liquids, the review of R1, then the anchor run.</li>
<li><b>Open for the author:</b> one boot of kernel 6.12 to rescue 87 unreadable run files (#79); tag spec-v0.2.1.</li>
</ul>
<p class="note" style="margin-top:4mm">Data: Gruber et al., J. Electrochem. Soc. 173, 120518 (2026), SI1 and Table I.
Force fields: Jorgensen et al. 1996 (OPLS-AA); Caleman et al., J. Chem. Theory Comput. 8, 61 (2012); LigParGen; Jensen and
Jorgensen, J. Chem. Theory Comput. 2, 1499 (2006); CL&amp;P; Wang and Wu 2026 (OPLS&amp;Pol). Runs:
2026-12-12_gruber-vc-Tscan-M1 (density), 2026-12-13_gruber-vc-nvt-Tscan-M1, 2026-12-16_gruber-vc-nvt-T0T45-b,
2026-12-03_gruber-vc-nvt-25C, 2026-12-04_gruber-vc-nvt-25C-b, 2026-12-16_gruber-vc-viscosity-gk-T,
2026-12-08_m1-box-replicate, 2026-12-17_li-vc-binding. Decisions: docs/decisions/delegated-2026-12-19.md. Generated by
docs/research/summary_261220/build.py.</p>
</body></html>"""
(OUT / "summary.html").write_text(html, encoding="utf-8")
subprocess.run(["chromium", "--headless", "--no-sandbox", "--disable-gpu", "--no-pdf-header-footer",
                f"--print-to-pdf={OUT / 'summary.pdf'}", f"file://{OUT / 'summary.html'}"],
               check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
print(json.dumps({"nrun": NRUN, "walden": walden, "EA": EA, "EAX": EAX, "ea_same": ea_same, "R_k": R_k, "ka": ka,
                  "drho": drho, "press": press, "long_ns": long_ns, "beta_m20": beta_m20}, indent=1, default=float))
