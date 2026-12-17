"""Summary of 15 December 2026: what the 20 ns runs say about 1 M LiPF6 in EC:DMC:EMC 30:35:35 vol % + 1.5 wt % VC.

Replaces the transport numbers and activation energies of docs/research/summary_261212 (1.5 ns runs).
Every number is read or calculated here from:
  ../Lit/Gruber_2026_..._SI1.csv                                   measured eta, rho, sigma at 1 M (next to this repo)
  docs/research/summary/literature.json                            Gruber Table I constants
  UCMD_RUNS/2026-12-12_gruber-vc-Tscan-M1/result/summary.json      density, and the superseded 1.5 ns transport
  UCMD_RUNS/2026-12-13_gruber-vc-nvt-Tscan-M1/result/              20 ns runs at -20, 0 and 45 C
  studies/2026-12-03_gruber-vc-nvt-25C, 2026-12-04_...-b, result/  six 20 ns segments at 25 C
  data/msd.json (msd_check.py), data/viscosity_intact.json (viscosity_intact.py)
Run: ucmd-analysis/.venv/bin/python docs/research/summary_261215/build.py   -> out/summary.html, out/summary.pdf
"""
import csv, json, math, os, subprocess, statistics as st
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
RUNS = Path(os.environ.get("UCMD_RUNS", Path.home() / "ucmd-runs"))
OUT = HERE / "out"; OUT.mkdir(exist_ok=True)
jl = lambda p: json.loads(Path(p).read_text())
G = jl(ROOT / "docs/research/summary/literature.json")["entries"]["gruber2026_table1_dcw_mass_action"]["value"]
DCW, MA = G["DCW"], G["mass_action"]
TS = [-20, 0, 25, 45]
KB_T = lambda t: 8.314462618e-3 * (t + 273.15)

# ---- measured
exp = {}
for r in csv.reader(l for l in (ROOT.parent / "Lit/Gruber_2026_J._Electrochem._Soc._173_120518_SI1.csv").read_text().splitlines()
                    if l and not l.startswith("#")):
    if r[0] != "T_degC" and float(r[1]) == 1.0 and r[5]:
        exp[int(float(r[0]))] = dict(eta=float(r[2]), rho=float(r[3]), sig=float(r[5]))

# ---- model: 20 ns runs. One run per temperature (block SEM); 25 C: six segments (SE over segments)
NVT = RUNS / "2026-12-13_gruber-vc-nvt-Tscan-M1/result"
tag = {-20: "Tm20", 0: "T0", 45: "T45"}
KEYS = ["D_Li_m2_per_s", "D_PF6_m2_per_s", "kappa_S_per_m", "kappa_NE_S_per_m", "t_plus_COM"]
md = {t: {k: (d[k]["mean"], d[k]["sem"]) for k in KEYS} for t in tag for d in [jl(NVT / f"transport_{tag[t]}_formal.txt")]}
seg = [jl(ROOT / f"studies/{a}/result/transport_s{i}{b}_formal.txt")
       for a, b in (("2026-12-03_gruber-vc-nvt-25C", ""), ("2026-12-04_gruber-vc-nvt-25C-b", "_b")) for i in (1, 2, 3)]
md[25] = {k: (st.mean(v), st.stdev(v) / len(v) ** .5) for k in KEYS for v in [[s[k]["mean"] for s in seg]]}
c_md = seg[0]["_meta"]["frames"]["c_e_mol_per_L"]
summ = {int(r["T_C"]): r for r in jl(NVT / "summary.json")["rows"]}
free = {t: summ[t]["free_Li"][0] for t in TS}
msd = jl(HERE / "data/msd.json")
blk = msd["NVT20 -20"]["free_blocks"]; free_late = st.mean(blk[5:])

# ---- density, and the superseded transport
scan = {}
for e in jl(RUNS / "2026-12-12_gruber-vc-Tscan-M1/result/summary.json"): scan.setdefault(int(e["T_C"]), []).append(e)
old = {t: {k: st.mean(e[k] for e in scan[t]) for k in ("rho_md", "D_Li", "D_PF6", "kappa_NE_formal_mS_cm", "free_Li_fraction")} for t in TS}
drho = {t: 100 * (old[t]["rho_md"] / exp[t]["rho"] - 1) for t in TS}

# ---- activation energies
def ea(ts, y): return -np.polyfit([1 / (t + 273.15) for t in ts], np.log(y), 1)[0] * 8.314462618e-3
rng = np.random.default_rng(1)
def ea_err(ts, k):
    m = np.array([md[t][k][0] for t in ts]); s = np.array([md[t][k][1] for t in ts]) / m
    return ea(ts, m), float(np.std([ea(ts, m * np.exp(s * rng.standard_normal(len(m)))) for _ in range(4000)]))
W = [0, 25, 45]
EA = {k: (ea_err(W, k), ea_err(TS, k)) for k in ("D_Li_m2_per_s", "D_PF6_m2_per_s", "kappa_NE_S_per_m")}
EAo = {"D_Li_m2_per_s": ea(TS, [old[t]["D_Li"] for t in TS]), "D_PF6_m2_per_s": ea(TS, [old[t]["D_PF6"] for t in TS]),
       "kappa_NE_S_per_m": ea(TS, [old[t]["kappa_NE_formal_mS_cm"] for t in TS])}
EXs = [ea(w, [exp[t]["sig"] for t in w]) for w in (W, TS)]
EXe = [ea(w, [1 / exp[t]["eta"] for t in w]) for w in (W, TS)]

# ---- viscosity and Walden at 25 C
V = jl(HERE / "data/viscosity_intact.json"); w = V["without_s2"]
eta, deta = w["eta_mPa_s"], w["eta_sd_mPa_s"]; ex25 = exp[25]
r_eta, dr_eta = eta / ex25["eta"], deta / ex25["eta"]
k25, dk25 = md[25]["kappa_S_per_m"]; s25 = ex25["sig"] / 10
r_k = s25 / k25; dr_k = r_k * dk25 / k25; sig2 = math.hypot(dr_eta, dr_k)
assert abs(r_eta - r_k) < 2 * sig2 and abs(V["ratio"] - r_k) < 2 * math.hypot(V["eta_sd_mPa_s"] / ex25["eta"], dr_k)
dcw = lambda c, e, rho: 10 ** (DCW["A_text"] + DCW["alpha_text"] * math.log10(c / e) + DCW["gamma"] * math.log10(rho)) / 10
k_dcw = dcw(c_md, eta, old[25]["rho_md"])
dD = V["dD"] * V["eta_mPa_s"] / eta
ne_yh = md[25]["kappa_NE_S_per_m"][0] * (1 + 2 * dD / (md[25]["D_Li_m2_per_s"][0] + md[25]["D_PF6_m2_per_s"][0]))
alpha = lambda ka, c: (-1 + math.sqrt(1 + 4 * ka * c)) / (2 * ka * c)
ka = {t: (1 - a) / (a * a * c_md) for t in TS for a in [free_late if t == -20 else free[t]]}

ion = {t: md[t]['kappa_S_per_m'][0] / md[t]['kappa_NE_S_per_m'][0] for t in TS}

# ---- figures
INK, MUT, GRID = "#191919", "#666666", "#e4e4e4"
def svg(w, h, body): return f'<svg viewBox="0 0 {w} {h}" width="100%" xmlns="http://www.w3.org/2000/svg" font-family="DejaVu Sans, sans-serif" font-size="10" fill="{MUT}">' + "".join(body) + "</svg>"
def axes(w, h, L, R, T, B, xt, yt, X, Y, xl, yl):
    b = [f'<line x1="{L}" x2="{w-R}" y1="{Y(v):.1f}" y2="{Y(v):.1f}" stroke="{GRID}"/><text x="{L-6}" y="{Y(v)+3.5:.1f}" text-anchor="end">{s}</text>' for v, s in yt]
    b += [f'<text x="{X(v):.1f}" y="{h-B+15}" text-anchor="middle">{s}</text>' for v, s in xt]
    b += [f'<line x1="{L}" x2="{w-R}" y1="{h-B}" y2="{h-B}" stroke="#999"/>', f'<text x="{(L+w-R)/2}" y="{h-4}" text-anchor="middle">{xl}</text>',
          f'<text x="11" y="{(T+h-B)/2}" transform="rotate(-90 11 {(T+h-B)/2})" text-anchor="middle">{yl}</text>']
    return b
W1, H1, L, R, T, B = 620, 250, 52, 170, 12, 36
X = lambda t: L + 18 + (t + 20) / 65 * (W1 - L - R - 36)
Y = lambda v: T + (math.log10(20) - math.log10(v)) / (math.log10(20) - math.log10(.1)) * (H1 - T - B)
g = axes(W1, H1, L, R, T, B, [(t, f"{t} °C".replace("-", "−")) for t in TS], [(v, str(v)) for v in (.1, .3, 1, 3, 10)], X, Y, "temperature", "conductivity / mS cm⁻¹ (log scale)")
SER = [("measured", "#191919", [(t, exp[t]["sig"], 0) for t in TS], -5),
       ("M1, Nernst–Einstein", "#2a78d6", [(t, *(10 * v for v in md[t]["kappa_NE_S_per_m"])) for t in TS], 6),
       ("M1, collective", "#eb6834", [(t, *(10 * v for v in md[t]["kappa_S_per_m"])) for t in TS], 6)]
for name, col, pts, dy in SER:
    g.append(f'<polyline points="{" ".join(f"{X(t):.1f},{Y(v):.1f}" for t, v, _ in pts)}" fill="none" stroke="{col}" stroke-width="2"/>')
    for t, v, e in pts:
        if e: g.append(f'<line x1="{X(t):.1f}" x2="{X(t):.1f}" y1="{Y(v+e):.1f}" y2="{Y(v-e):.1f}" stroke="{col}" stroke-width="1.5"/>')
        hollow = t == -20 and name != "measured"
        g.append(f'<circle cx="{X(t):.1f}" cy="{Y(v):.1f}" r="4" fill="{"#fff" if hollow else col}" stroke="{col if hollow else "#fff"}" stroke-width="{2 if hollow else 1.2}"/>')
    g.append(f'<text x="{X(45)+12:.1f}" y="{Y(pts[-1][1])+3.5+dy:.1f}" fill="{INK}">{name}</text>')
g.append(f'<text x="{X(-20)+10:.1f}" y="{Y(.112):.1f}">hollow: not yet diffusive</text>')
FIG1 = svg(W1, H1, g)

XL = lambda p: L + (math.log10(p) - 1) / (math.log10(6000) - 1) * (W1 - L - R)
YB = lambda v: T + (1.2 - v) / 1.2 * (H1 - T - B)
g = [f'<rect x="{XL(a):.1f}" width="{XL(b)-XL(a):.1f}" y="{T}" height="{H1-T-B}" fill="{f}"/><text x="{(XL(a)+XL(b))/2:.1f}" y="{H1-B-8}" text-anchor="middle">{s}</text>'
     for a, b, f, s in ((30, 150, "#f6ebe4", "fit, 1.5 ns runs"), (390, 1950, "#e8f0fa", "fit, 20 ns runs"))]
g += axes(W1, H1, L, R, T, B, [(v, f"{v:g}") for v in (10, 30, 100, 300, 1000, 3000)], [(v, f"{v:g}") for v in (0, .2, .4, .6, .8, 1)], XL, YB, "time lag / ps", "slope β of Li⁺ MSD (1 = diffusive)")
g.append(f'<line x1="{L}" x2="{W1-R}" y1="{YB(1):.1f}" y2="{YB(1):.1f}" stroke="#666" stroke-dasharray="4 3"/>')
BETA = {}
for t, key, col, dy in ((-20, "NVT20 -20", "#84b9f3", 0), (0, "NVT20 0", "#338ced", 5), (25, "NVT20 25 s1", "#1b64be", -6), (45, "NVT20 45", "#0e3d7e", 3)):
    q = np.array(msd[key]["lag_ps"]); y = np.array(msd[key]["Li"]); lo, hi = np.log(q), np.log(y)
    b = [(q[i], np.polyfit(lo[max(0, i-2):i+3], hi[max(0, i-2):i+3], 1)[0]) for i in range(len(q)) if 10 <= q[i] <= 6000]
    g.append(f'<polyline points="{" ".join(f"{XL(a):.1f},{YB(min(v,1.2)):.1f}" for a, v in b)}" fill="none" stroke="{col}" stroke-width="2"/>')
    g.append(f'<text x="{XL(b[-1][0])+8:.1f}" y="{YB(b[-1][1])+3.5+dy:.1f}" fill="{INK}">{t} °C</text>'.replace("-20 °C", "−20 °C"))
    f = lambda a, z: float(np.polyfit(lo[(q >= a) & (q <= z)], hi[(q >= a) & (q <= z)], 1)[0]); BETA[t] = (f(29, 151), f(380, 1960), f(1950, 6100))
FIG2 = svg(W1, H1, g)

# ---- text
n = lambda t: str(t).replace("-", "−")
pm = lambda v, p, s=1: f"{v[0]*s:.{p}f} ± {v[1]*s:.{p}f}"
sg = lambda v, p=2: f"{v:+.{p}f}".replace("-", "−")
R_ne = {t: 10 * md[t]["kappa_NE_S_per_m"][0] / exp[t]["sig"] for t in TS}
R_k = {t: 10 * md[t]["kappa_S_per_m"][0] / exp[t]["sig"] for t in TS}
rows = "".join(f"<tr><td>{n(t)}</td><td>{sg(drho[t])}</td><td>{pm(md[t]['D_Li_m2_per_s'],2,1e11)}</td><td>{pm(md[t]['D_PF6_m2_per_s'],2,1e11)}</td>"
    f"<td>{pm(md[t]['kappa_NE_S_per_m'],2,10)}</td><td>{pm(md[t]['kappa_S_per_m'],2,10)}</td><td>{exp[t]['sig']:.2f}</td><td>{R_ne[t]:.2f}</td><td>{R_k[t]:.2f}</td><td>{free[t]:.2f}</td></tr>" for t in TS)
lab = {"D_Li_m2_per_s": "Li⁺ diffusion, M1", "D_PF6_m2_per_s": "PF₆⁻ diffusion, M1", "kappa_NE_S_per_m": "Nernst–Einstein conductivity, M1"}
erows = "".join(f"<tr><td>{lab[k]}</td><td>{EA[k][0][0]:.1f} ± {EA[k][0][1]:.1f}</td><td>{EA[k][1][0]:.1f}</td><td>{EAo[k]:.1f}</td></tr>" for k in lab)
erows += f"<tr><td>Conductivity, measured</td><td>{EXs[0]:.1f}</td><td>{EXs[1]:.1f}</td><td>unchanged</td></tr><tr><td>Fluidity 1/η, measured</td><td>{EXe[0]:.1f}</td><td>{EXe[1]:.1f}</td><td>unchanged</td></tr>"
e0 = EA["D_Li_m2_per_s"][0][0]; e1 = EA["kappa_NE_S_per_m"][0][0]
html = f"""<!doctype html><html lang="en"><head><meta charset="utf-8"><title>Gruber electrolyte: results of the 20 ns runs</title><style>
@page {{ size:A4; margin:13mm 15mm 12mm; }}
body {{ font:9.1pt/1.4 "DejaVu Sans",sans-serif; color:{INK}; margin:0; }}
h1 {{ font-size:16pt; line-height:1.25; margin:0 0 2mm; }} h2 {{ font-size:11.5pt; margin:4.5mm 0 1.2mm; break-after:avoid; }}
p {{ margin:0 0 2.2mm; }} .sub, figcaption, .note {{ color:{MUT}; font-size:8.3pt; }}
table {{ width:100%; border-collapse:collapse; font-size:8.2pt; margin:1.5mm 0; break-inside:avoid; }}
th,td {{ border-bottom:1px solid {GRID}; padding:1.1mm 1.2mm; text-align:right; font-variant-numeric:tabular-nums; vertical-align:bottom; }} td {{ white-space:nowrap; }} table.t td {{ white-space:normal; }}
th {{ color:{MUT}; font-weight:600; font-size:7.6pt; }} th:first-child,td:first-child, table.t td, table.t th {{ text-align:left; }} table.t td {{ vertical-align:top; }}
figure {{ margin:3mm 0; break-inside:avoid; }} ul {{ margin:0 0 2mm; padding-left:5mm; }} li {{ margin-bottom:1.3mm; }}
</style></head><body>
<h1>The model gets the density right, but conducts too little, and more so in the cold</h1>
<p class="sub">1 M LiPF₆ in EC:DMC:EMC 30:35:35 vol % + 1.5 wt % VC, 15 December 2026, preliminary. M1 is the fixed-charge OPLS-AA/LigParGen model with ion charges scaled by 0.75. This summary replaces the transport values and activation energies of 12 December, which came from 1.5 ns runs.</p>

<ul>
<li><b>Density</b> agrees with Gruber et al. (2026) within {max(abs(v) for v in drho.values()):.1f} % from −20 to 45 °C.</li>
<li><b>Conductivity</b> is too low everywhere. At 25 °C the model gives {10*k25:.1f} ± {10*dk25:.1f} mS/cm against {ex25['sig']:.1f} measured, about half. At 0 °C it reaches a fifth, and at −20 °C about a twentieth.</li>
<li><b>Temperature dependence</b> is about twice as steep as measured: {e1:.0f} against {EXs[0]:.1f} kJ/mol between 0 and 45 °C. The 1.5 ns runs had understated this.</li>
<li><b>Viscosity</b> of the model is now available at 25 °C: {eta:.1f} ± {deta:.1f} mPa·s, {r_eta:.1f} times the measured value. That is enough to account for the low conductivity at 25 °C, but the error is large.</li>
<li><b>Ion pairing</b> decreases on cooling, so stronger pairing is not the reason for the poor conductivity in the cold.</li>
</ul>

<h2>Conductivity from −20 to 45 °C</h2>
<figure>{FIG1}<figcaption>Conductivity at 1 M. Model values use the full ionic charges; with the scaled charges they are 0.56 times as large. Nernst–Einstein assumes that ions move independently; the collective value includes their correlations and is the one to compare with experiment. Bars: standard errors.</figcaption></figure>
<table><tr><th>T / °C</th><th>density error / %</th><th>D(Li⁺)</th><th>D(PF₆⁻)</th><th>Nernst–Einstein</th><th>collective</th><th>measured</th><th>N.–E. ÷ measured</th><th>collective ÷ measured</th><th>free Li⁺ fraction</th></tr>{rows}</table>
<p class="note">D in 10⁻¹¹ m²/s, conductivities in mS/cm. 25 °C: mean of six 20 ns segments ± standard error. Other temperatures: one 20 ns run ± error from five blocks, which probably understates the true uncertainty. Simulated concentration {c_md:.2f} M. No finite-size correction. Densities come from separate constant-pressure runs. All 20 ns runs at −20, 0 and 45 °C meet the temperature criterion.</p>

<h2>Why the activation energies changed</h2>
<table><tr><th>Activation energy / kJ mol⁻¹</th><th>0 to 45 °C (use this)</th><th>−20 to 45 °C</th><th>12 December, −20 to 45 °C (superseded)</th></tr>{erows}</table>
<p>In the 1.5 ns runs, diffusion was fitted at lags of about 30–150 ps. There the ions are still partly held in place by their neighbours, and the mean-square displacement (MSD) grows more slowly than time. This makes D too large, most of all in the cold, and so flattens the temperature dependence. The 20 ns runs are fitted at 0.4–2 ns.</p>
<figure>{FIG2}<figcaption>Local slope β = d ln MSD / d ln t for Li⁺. D is well defined only where β is close to 1. The 25 °C line is one of the six segments.</figcaption></figure>
<p>At −20 °C, β is only {BETA[-20][1]:.2f} in the new fit window and {BETA[-20][2]:.2f} at 2–6 ns. <b>The −20 °C values for diffusion and Nernst–Einstein conductivity are therefore upper limits</b>, and the 0 to 45 °C activation energies are the ones to quote. At 0 °C (β = {BETA[0][1]:.2f}) a smaller bias of the same kind remains. The errors in the table cover statistical noise only.</p>

<h2>Viscosity and the Walden comparison at 25 °C</h2>
<p>The 12 December summary said that the viscosity had no result. That was wrong: three 1 ns Green–Kubo runs had finished on 8 December, but part of each output file cannot be read. Five of the nine planned 300 ps segments are intact. One run fails the study's temperature criterion, which leaves three segments, the minimum set beforehand.</p>
<table><tr><th>Segments used</th><th>η, model / mPa·s</th><th>η, measured / mPa·s</th><th>ratio</th></tr>
<tr><td>3, meeting all criteria</td><td>{eta:.1f} ± {deta:.1f}</td><td>{ex25['eta']:.2f}</td><td>{r_eta:.2f} ± {dr_eta:.2f}</td></tr>
<tr><td>all 5 intact</td><td>{V['eta_mPa_s']:.1f} ± {V['eta_sd_mPa_s']:.1f}</td><td>{ex25['eta']:.2f}</td><td>{V['ratio']:.2f} ± {V['eta_sd_mPa_s']/ex25['eta']:.2f}</td></tr></table>
<p>The measured conductivity is {r_k:.2f} ± {dr_k:.2f} times the model's. The viscosity is too high by about the same factor, so by the rule fixed before the runs the low conductivity is <b>explained by the viscosity</b>. Gruber's density-corrected Walden relation agrees: with the model's own viscosity and density it predicts {10*k_dcw:.1f} mS/cm, and the simulation gives {10*k25:.1f} ± {10*dk25:.1f}. With errors this large, the test would also pass for ratios between about {r_k-2*sig2:.1f} and {r_k+2*sig2:.1f}, so it is weak support. It also holds only with full ionic charges; with the scaled charges, part of the gap stays unexplained.</p>
<p>The earlier viscosity runs point the same way: this model gives 4.2 times the measured viscosity for LiPF₆ in EC:EMC and 2.8 times for pure EMC. The solvent itself is too viscous.</p>

<h2>Ion pairing and the mass-action model</h2>
<p>The free Li⁺ fraction rises from {free[45]:.2f} at 45 °C to {free[0]:.2f} at 0 °C and about {free_late:.2f} at −20 °C (second half of the run; it drifted upwards before that). The 1.5 ns runs had shown it as flat, probably because the cold runs still carried the ion structure of the 25 °C starting point. Read as an association constant, the model gives {ka[0]:.2f}, {ka[25]:.2f} and {ka[45]:.2f} L/mol at 0, 25 and 45 °C, and about {ka[-20]:.2f} at −20 °C. Gruber et al. fit one constant for all temperatures, {MA['Ka_L_per_mol']:.2f} or 0.09 L/mol depending on the fit. The model thus pairs more strongly and with a clear temperature trend. Their constant is a fit parameter and not a measured population, so this is a comparison of two models.</p>
<p>One point is unexplained: at −20 °C the collective conductivity is only {ion[-20]:.2f} of the Nernst–Einstein value, against {ion[25]:.2f} at 25 °C, although fewer ions are paired. Incomplete sampling in the cold is one possible cause.</p>

<h2>Comparison with the literature</h2>
<table class="t"><tr><th style="width:27%">Our result</th><th>Published work</th><th style="width:21%">Reading</th></tr>
<tr><td>Conductivity about half of measured at 25 °C, 1 M</td><td>Borodin 2009 cites earlier simulations a factor of 6 too low at 1 M. Maiti 2023 finds unscaled OPLS nearly ten times too low at high salt content, and still too low with charges scaled by 0.8.</td><td>Known weakness of fixed-charge models</td></tr>
<tr><td>Fewer ion pairs in the cold</td><td>Lehnert 2025, also with charges scaled by 0.75, finds the fraction of free ions decreasing with temperature.</td><td>Agrees</td></tr>
<tr><td>Activation energy about twice the measured one</td><td>No published fixed-charge value found for this mixture. Lehnert 2025 uses one charge scaling for all temperatures and advises care with its low-temperature parameters.</td><td>Apparently new; needs a wider search</td></tr>
<tr><td>Polarizable model not yet run on this mixture</td><td>Maiti 2023 and Borodin 2009 report much better conductivities with polarizable models.</td><td>Supports testing it next</td></tr></table>

<h2>What is still open</h2>
<ul>
<li><b>The cause of the steep temperature dependence.</b> The model's viscosity is known only at 25 °C. Whether viscosity also explains the gap in the cold is not tested, nor is the idea that fixed charges cause it.</li>
<li><b>Li⁺ transference number.</b> It is not resolved at any temperature ({pm(md[25]['t_plus_COM'],2)} at 25 °C, relative to the centre of mass), and Gruber et al. report no measured value.</li>
<li><b>Finite box size.</b> With the model's viscosity, the standard correction would raise D(Li⁺) at 25 °C from {md[25]['D_Li_m2_per_s'][0]*1e11:.1f} to {(md[25]['D_Li_m2_per_s'][0]+dD)*1e11:.1f} × 10⁻¹¹ m²/s and the Nernst–Einstein conductivity from {10*md[25]['kappa_NE_S_per_m'][0]:.1f} to {10*ne_yh:.1f} mS/cm. It does not close the gap.</li>
<li><b>Reproducibility.</b> Three repeat runs of the related EC:EMC system (20 °C, 10 ns) reproduced ion diffusion within errors (Li⁺ 4.9 ± 0.4 against 4.5 ± 0.1 × 10⁻¹¹ m²/s). EMC diffusion differed by 2.6 standard errors, so real run-to-run scatter exceeds the quoted errors in places.</li>
<li><b>Density may be right for the wrong reason.</b> Pure EMC is 2.8 % too dense in this model, so errors may cancel in the mixture.</li>
</ul>

<h2>Suggested next runs</h2>
<ol style="margin:0;padding-left:5mm">
<li>Repeat the 25 °C viscosity with complete output files, and add 0 and 45 °C. This shows whether viscosity explains the temperature dependence.</li>
<li>Two more 20 ns runs each at 0 and 45 °C, so that the errors come from independent runs as at 25 °C.</li>
<li>A much longer run at −20 °C, or leave this temperature out: 20 ns is too short to reach normal diffusion.</li>
</ol>
<p class="note" style="margin-top:4mm">Data: Gruber et al., J. Electrochem. Soc. 173, 120518 (2026), SI1. Literature: Lehnert et al., J. Electrochem. Soc. 172, 050523 (2025); Maiti et al., Phys. Chem. Chem. Phys. 25, 20350 (2023); Borodin and Smith, J. Phys. Chem. B 113, 1763 (2009). Runs: 2026-12-13_gruber-vc-nvt-Tscan-M1, 2026-12-03_gruber-vc-nvt-25C, 2026-12-04_gruber-vc-nvt-25C-b, 2026-12-08_gruber-vc-viscosity-gk, 2026-12-12_gruber-vc-Tscan-M1 (density), 2026-12-08_m1-box-replicate. Generated by docs/research/summary_261215/build.py.</p>
</body></html>"""
(OUT / "summary.html").write_text(html, encoding="utf-8")
subprocess.run(["chromium", "--headless", "--no-sandbox", "--disable-gpu", "--no-pdf-header-footer", f"--print-to-pdf={OUT/'summary.pdf'}",
                f"file://{OUT/'summary.html'}"], check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
print("EA", EA, "old", EAo, "exp", EXs, EXe); print("beta", BETA); print("ratios", R_ne, R_k); print("Ka", ka, "walden", r_eta, dr_eta, r_k, dr_k, "dcw", k_dcw, "dD", dD, "free", free, free_late, "drho", drho)
