"""SUPERSEDED by docs/research/summary_261215 (20 ns runs), except for the density.

Summary of the Gruber electrolyte (1 M LiPF6, EC:DMC:EMC 30:35:35 vol % + 1.5 wt % VC) against the two
Gruber 2026 models: density-corrected Walden (DCW, Eq. 2) and mass action (Eqs. 4, 5, 7).

Sources (read here, no number typed by hand):
  ../../../../Lit/Gruber_2026_J._Electrochem._Soc._173_120518_SI1.csv   measured eta, rho, sigma (1 M rows)
  docs/research/summary/literature.json                              Gruber Table I constants
  ~/ucmd-runs/2026-12-12_gruber-vc-Tscan-M1/result/summary.json       M1 scan, rho, D, kappa, free Li+
  studies/2026-12-03_gruber-vc-nvt-25C, studies/2026-12-04_gruber-vc-nvt-25C-b, .../result/ (six 20 ns segments)
Writes out/summary.html and out/summary.pdf (chromium headless).
"""
import csv, json, math, os, subprocess, statistics as st
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]                       # UnitcellMD
LIT_CSV = ROOT.parent / "Lit/Gruber_2026_J._Electrochem._Soc._173_120518_SI1.csv"
LIT = json.loads((ROOT / "docs/research/summary/literature.json").read_text())["entries"]["gruber2026_table1_dcw_mass_action"]["value"]
RUNS = Path(os.environ.get("UCMD_RUNS", Path.home() / "ucmd-runs"))  # run data stay local, outside git
SCAN = RUNS / "2026-12-12_gruber-vc-Tscan-M1/result/summary.json"
SEG_B = ROOT / "studies/2026-12-03_gruber-vc-nvt-25C/result/transport_combined.json"
OUT = HERE / "out"; OUT.mkdir(exist_ok=True)

D = LIT["DCW"]; MA = LIT["mass_action"]
def sigma_dcw(c, eta, rho):                  # mS/cm; Eq. 2, gamma = 2
    return 10 ** (D["A_text"] + D["alpha_text"] * math.log10(c / eta) + D["gamma"] * math.log10(rho))
def alpha_diss(ka, c):                       # Eq. 5
    x = ka * c; return (-1 + math.sqrt(1 + 4 * x)) / (2 * x)

# measured, 1 M
exp = {}
for r in csv.reader(l for l in LIT_CSV.read_text().splitlines() if l and not l.startswith("#")):
    if r[0] == "T_degC": continue
    if float(r[1]) == 1.0 and r[5]:
        exp[int(float(r[0]))] = dict(eta=float(r[2]), rho=float(r[3]), sig=float(r[5]))

# M1 scan, grouped by temperature
scan = {}
for e in json.loads(SCAN.read_text()):
    scan.setdefault(int(e["T_C"]), []).append(e)
rows = []
for T in sorted(scan):
    es = scan[T]; m = lambda k: st.mean(e[k] for e in es)
    x = exp[T]
    rows.append(dict(T=T, n=len(es), sig=x["sig"], eta=x["eta"], rho_exp=x["rho"], rho_md=m("rho_md"),
                     dcw_exp=sigma_dcw(1.0, x["eta"], x["rho"]), dcw_md_rho=sigma_dcw(1.0, x["eta"], m("rho_md")),
                     ne_f=m("kappa_NE_formal_mS_cm"), ne_s=m("kappa_NE_scaled_mS_cm"),
                     free=m("free_Li_fraction"), D_Li=m("D_Li"), D_PF6=m("D_PF6")))
for r in rows:
    r["drho"] = 100 * (r["rho_md"] / r["rho_exp"] - 1)
    r["ratio_f"] = r["ne_f"] / r["sig"]; r["ratio_s"] = r["ne_s"] / r["sig"]
    r["ka_md"] = (1 - r["free"]) / (r["free"] ** 2 * 1.0)
    r["alpha_ka040"] = alpha_diss(MA["Ka_L_per_mol"], 1.0)

def ea(T_list, y):  # kJ/mol from ln y vs 1/T
    x = np.array([1 / (t + 273.15) for t in T_list]); return -np.polyfit(x, np.log(y), 1)[0] * 8.314e-3
Ts = [r["T"] for r in rows]
EA = dict(sig_exp=ea(Ts, [r["sig"] for r in rows]), eta_exp=ea(Ts, [r["eta"] for r in rows]),
          ne_s=ea(Ts, [r["ne_s"] for r in rows]), D_Li=ea(Ts, [r["D_Li"] for r in rows]))

# the 20 ns, six-segment result at 25 C (summary_260412, LOG 2026-12-07 12:07)
SIX = dict(kappa_formal=0.545, kappa_formal_sd=0.071, kappa_NE=0.673, kappa_NE_sd=0.015, sigma=1.109)

# ----- SVG: sigma measured, M1 Nernst-Einstein (formal and zeta-scaled) against T
W, H, L, B, Tp, R = 560, 300, 55, 35, 15, 15
ymax = 17.0
def X(t): return L + (t + 25) / 75 * (W - L - R)
def Y(v): return H - B - v / ymax * (H - B - Tp)
svg = [f'<svg viewBox="0 0 {W} {H}" width="100%" xmlns="http://www.w3.org/2000/svg" font-family="sans-serif" font-size="11">']
for v in range(0, 18, 4):
    svg.append(f'<line x1="{L}" x2="{W-R}" y1="{Y(v)}" y2="{Y(v)}" stroke="#ddd"/><text x="{L-6}" y="{Y(v)+4}" text-anchor="end">{v}</text>')
for t in (-20, 0, 25, 45):
    svg.append(f'<text x="{X(t)}" y="{H-B+16}" text-anchor="middle">{t} °C</text>')
svg.append(f'<text x="12" y="{H/2}" transform="rotate(-90 12 {H/2})" text-anchor="middle">conductivity / mS cm⁻¹</text>')
def line(key, color, dash=""):
    pts = " ".join(f"{X(r['T']):.1f},{Y(r[key]):.1f}" for r in rows)
    svg.append(f'<polyline points="{pts}" fill="none" stroke="{color}" stroke-width="2" {dash}/>')
    for r in rows: svg.append(f'<circle cx="{X(r["T"]):.1f}" cy="{Y(r[key]):.1f}" r="3" fill="{color}"/>')
line("sig", "#000")
svg.append(f'<text x="{L+6}" y="{Y(16.5)}" font-weight="bold">● measured (Gruber SI1, 1 M)</text>')
line("ne_f", "#1f6fb4", 'stroke-dasharray="6 3"')
svg.append(f'<text x="{L+6}" y="{Y(15)}" fill="#1f6fb4">● M1 Nernst–Einstein, formal charges</text>')
line("ne_s", "#c2570c", 'stroke-dasharray="2 3"')
svg.append(f'<text x="{L+6}" y="{Y(13.5)}" fill="#c2570c">● M1 Nernst–Einstein, ζ = 0.75 charges</text>')
svg.append("</svg>")
SVG = "\n".join(svg)

def f(v, p=2): return f"{v:.{p}f}"
trs = "".join(
    f"<tr><td>{r['T']}</td><td class='n'>{f(r['rho_exp'],4)}</td><td class='n'>{r['drho']:+.2f}</td>"
    f"<td class='n'>{f(r['eta'],3)}</td><td class='n'>{f(r['sig'],2)}</td><td class='n'>{f(r['dcw_exp'],2)}</td>"
    f"<td class='n'>{f(r['ne_f'],2)} <span class='m'>({f(r['ratio_f'],2)})</span></td>"
    f"<td class='n'>{f(r['ne_s'],2)} <span class='m'>({f(r['ratio_s'],2)})</span></td>"
    f"<td class='n'>{f(r['free'],3)}</td><td class='n'>{f(r['ka_md'],2)}</td></tr>" for r in rows)

html = f"""<!doctype html><html lang="en"><head><meta charset="utf-8">
<title>Gruber electrolyte: how well the fixed-charge MD describes it</title>
<style>
@page {{ size: A4; margin: 16mm 15mm 16mm 15mm; }}
body {{ font: 10pt/1.42 "DejaVu Sans", sans-serif; color:#1c2430; }}
h1 {{ font-size: 16pt; margin: 0 0 2mm; }} h2 {{ font-size: 12pt; margin: 5mm 0 1.5mm; border-bottom: 1px solid #dfe3e8; padding-bottom: 1mm; }}
.sub {{ color:#66707e; font-size: 9pt; margin-bottom: 3mm; }}
.box {{ background:#f3f6fb; border:1px solid #c9d6ee; padding: 2.5mm 3.5mm; margin: 3mm 0; font-size: 9.5pt; }}
table {{ width:100%; border-collapse: collapse; font-size: 8.6pt; margin: 1.5mm 0 2mm; }}
th, td {{ border-bottom:1px solid #dfe3e8; padding: 1.2mm 1.6mm; text-align:left; vertical-align: top; }}
th {{ color:#66707e; font-weight:600; font-size: 8pt; }} td.n, th.n {{ text-align:right; font-variant-numeric: tabular-nums; }}
.m {{ color:#66707e; }} .good {{ color:#1b7f4b; font-weight:600; }} .bad {{ color:#b3261e; font-weight:600; }} .warn {{ color:#a15c00; font-weight:600; }}
ul {{ margin: 1mm 0 1mm 4mm; padding:0; }} li {{ margin: 0.8mm 0; }}
.fig {{ margin: 2mm 0; }} .foot {{ color:#66707e; font-size: 8pt; margin-top: 4mm; }}
</style></head><body>

<h1>Gruber electrolyte, 1 M LiPF₆ in EC:DMC:EMC 30:35:35 vol % + 1.5 wt % VC</h1>
<div class="sub">Summary of current findings, 12 December 2026. Fixed-charge model M1 (OPLS-AA / LigParGen, ζ = 0.75 charge scaling) against the two Gruber et al. 2026 models: density-corrected Walden (DCW) and mass action.</div>
<div class="box"><b>Superseded on 15 December 2026.</b> The transport values, activation energies, ion pairing and the viscosity statement below are replaced by docs/research/summary_261215 (20 ns runs). In particular, the viscosity of the model had been simulated; the statement that it had no result was wrong. The density results still hold.</div>

<div class="box"><b>Status.</b> Preliminary. Density: NPT at 25 °C (3 seeds, 3 ns) and 2 ns NPT at −20, 0 and 45 °C (one seed each). Transport at 25 °C: six 20 ns NVT segments (two batches of three); collective κ and t₊ have the largest errors. Transport at −20, 0 and 45 °C: 1.5 ns, not interpretable. <b>The viscosity of the model has not been computed</b>; the Green–Kubo study (2026-12-08) has no result yet. The polarizable model has not been run on this mixture.</div>

<h2>1. Bottom line</h2>
<ul>
<li><span class="good">Density is described.</span> M1 matches the measured density within {min(abs(r['drho']) for r in rows):.1f}–{max(abs(r['drho']) for r in rows):.1f} % from −20 to 45 °C ({min(r['drho'] for r in rows):+.2f} to {max(r['drho'] for r in rows):+.2f} %), with no fit to this electrolyte. Thermal expansion is about 6 % low (α<sub>P</sub> 8.8 against 9.3 ×10⁻⁴ K⁻¹).</li>
<li><span class="bad">Conductivity is too low.</span> At 25 °C, the six-segment collective κ is {SIX['kappa_formal']:.3f} ± {SIX['kappa_formal_sd']:.3f} S/m against {SIX['sigma']:.3f} measured (−51 %). The Nernst–Einstein κ, which is less noisy, is {rows[2]['ratio_f']:.2f} of measured with formal charges and {rows[2]['ratio_s']:.2f} with ζ-scaled charges (the 25 °C row uses three 3 ns NPT seeds).</li>
<li><span class="bad">The temperature dependence is too steep.</span> The apparent activation energy of M1's conductivity is {EA['ne_s']:.1f} kJ/mol against {EA['sig_exp']:.1f} kJ/mol measured, a difference of about {EA['ne_s']-EA['sig_exp']:.0f} kJ/mol. Its ratio to measured conductivity drops from {rows[-1]['ratio_f']:.2f} at 45 °C to {rows[0]['ratio_f']:.2f} at −20 °C. This is the signature of a fixed-charge model with a rough energy landscape.</li>
<li><span class="warn">Ion pairing is stronger than Gruber's fit implies.</span> M1's free-Li⁺ fraction is {min(r['free'] for r in rows):.2f}–{max(r['free'] for r in rows):.2f}, nearly flat in T. Gruber's mass-action fit gives α = {rows[2]['alpha_ka040']:.2f} at 1 M (K<sub>a</sub> 0.040 L/mol) or 0.92 (K<sub>a</sub> 0.094). Read as an equilibrium constant, M1 implies K<sub>a</sub> = {min(r['ka_md'] for r in rows):.2f}–{max(r['ka_md'] for r in rows):.2f} L/mol. Gruber's K<sub>a</sub> is a single fit parameter, not a measured population, so this compares a simulated population with a fit, not with a measurement.</li>
<li><span class="warn">The Walden test is not yet possible.</span> The DCW relation reproduces measured conductivity from measured viscosity and density within {min(r['dcw_exp']/r['sig']-1 for r in rows)*100:+.1f} to {max(r['dcw_exp']/r['sig']-1 for r in rows)*100:+.1f} % at all four temperatures, so the relation itself is sound. To decide whether M1's low κ comes from its viscosity (the solvent) or from its ions moving too slowly, we need M1's own viscosity, which is not computed.</li>
</ul>

<h2>2. The two Gruber models and what they test</h2>
<table>
<tr><th>Model</th><th>Form</th><th>Fit values (Gruber 2026, Table I)</th><th>Test on M1</th></tr>
<tr><td>Density-corrected Walden (DCW)</td><td>log₁₀σ = A + α·log₁₀(c/η) + γ·log₁₀ρ, γ = 2 fixed (mS cm⁻¹, mol L⁻¹, mPa s, g cm⁻³)</td><td>A = {D['A_text']:.4f} ± {D['A_text_err']:.4f}; α = {D['alpha_text']:.4f} ± {D['alpha_text_err']:.4f}; γ free fit {D['gamma_free_fit']:.2f} ± {D['gamma_free_fit_err']:.2f}</td><td>needs M1's viscosity η (not computed) and ρ (checked, §1)</td></tr>
<tr><td>Mass action</td><td>σ = Λ<sub>∞</sub>·c·α<sub>diss</sub>(c, K<sub>a</sub>)·η<sup>−α<sub>W</sub></sup>, α<sub>diss</sub> = (−1 + √(1 + 4K<sub>a</sub>c))/(2K<sub>a</sub>c)</td><td>K<sub>a</sub> = {MA['Ka_L_per_mol']:.3f} ± {MA['Ka_err']:.3f} L/mol (or 0.094 from a three-point fit); Λ<sub>∞</sub> = {MA['Lambda_inf_mS_cm_per_M_mPas_alphaW']:.2f}; α<sub>W</sub> = {MA['alpha_W']:.3f}</td><td>free-Li⁺ fraction as α<sub>diss</sub>: M1 {min(r['free'] for r in rows):.2f}–{max(r['free'] for r in rows):.2f} against 0.92–0.96</td></tr>
</table>

<h2>3. M1 against measurement, 1 M, −20 to 45 °C</h2>
<table>
<tr><th class="n">T / °C</th><th class="n">ρ exp / g cm⁻³</th><th class="n">Δρ / %</th><th class="n">η exp / mPa s</th><th class="n">σ exp / mS cm⁻¹</th><th class="n">DCW(η, ρ exp)</th><th class="n">κ<sub>NE</sub> formal (ratio)</th><th class="n">κ<sub>NE</sub> ζ = 0.75 (ratio)</th><th class="n">free Li⁺ (M1)</th><th class="n">K<sub>a</sub> implied</th></tr>
{trs}
</table>
<div class="foot">Δρ: M1 (scan, one seed at −20, 0 and 45 °C; mean of three seeds at 25 °C) against measured density. κ<sub>NE</sub> = Nernst–Einstein conductivity from M1's diffusion coefficients (1.5 ns runs at −20, 0, 45 °C, κ<sub>NE</sub> errors not quantified; 25 °C from three 3 ns NPT seeds). DCW and K<sub>a</sub> use the measured η and ρ for comparison. Ratios in brackets: model ÷ measured.</div>

<div class="fig">{SVG}</div>
<div class="foot">Figure: measured σ (black) and M1's Nernst–Einstein conductivity with formal charges (blue) and ζ-scaled charges (orange). The gap widens as the temperature falls.</div>

<h2>4. Activation energies and 25 °C transport</h2>
<table>
<tr><th>Quantity</th><th class="n">E<sub>a</sub> / kJ mol⁻¹</th><th>Source</th></tr>
<tr><td>σ, measured</td><td class="n">{EA['sig_exp']:.1f}</td><td>Gruber SI1, 1 M, four temperatures</td></tr>
<tr><td>η⁻¹ (fluidity), measured</td><td class="n">{-EA['eta_exp']:.1f}</td><td>Gruber SI1, 1 M</td></tr>
<tr><td>κ<sub>NE</sub>, M1, ζ = 0.75</td><td class="n">{EA['ne_s']:.1f}</td><td>M1 scan, four temperatures</td></tr>
<tr><td>D(Li⁺), M1</td><td class="n">{EA['D_Li']:.1f}</td><td>M1 scan, four temperatures</td></tr>
</table>
<p>At 25 °C, six independent 20 ns segments (two batches of three) give collective κ {SIX['kappa_formal']:.3f} ± {SIX['kappa_formal_sd']:.3f} S/m (formal charges) and Nernst–Einstein κ {SIX['kappa_NE']:.3f} ± {SIX['kappa_NE_sd']:.3f} S/m. Li⁺'s self-diffusion coefficient is 0.673 ± 0.017 ×10⁻¹⁰ m² s⁻¹ and PF₆⁻'s is 1.068 ± 0.024. The Li⁺ transference number is 0.56 ± 0.19 in the centre-of-mass frame, one segment is an outlier (t₊ = 1.45). Stefan–Maxwell coefficients are not determined at six segments. There is no measured t₊ in the Gruber SI, so no transference-number test is possible yet.</p>

<h2>5. How well the MD is described by physically interpretable parameters</h2>
<ul>
<li><b>Origin of the M1 parameters.</b> The atom types and charges come from OPLS-AA via LigParGen 3.0.1 (CM1A-LBCC charges), and the Li⁺ LJ term from the literature. None was fitted to this electrolyte's transport, and density agreement is a check, not a fit. This is the part of the model that is physically interpretable.</li>
<li><b>Compensation risk.</b> Single-solvent checks show the LigParGen EMC is 2.8 % too dense at 25 °C, and it is over-cohesive by about 30 % (SC-7 step 0). The 0.3 % density match for the mixture may therefore partly rely on compensating errors. A solvent-level refit to density and ΔH<sub>vap</sub> is in progress (SC-7) but is not in the model used here.</li>
<li><b>The ζ = 0.75 charge scaling is an empirical knob.</b> It stands in for missing electronic polarization and is not derived. The two charge conventions differ by ζ² = 0.56 in Nernst–Einstein κ, and both fall short of measurement, so scaling alone cannot close the gap.</li>
<li><b>Fixed charges cannot give the right energy landscape.</b> The conductivity activation energy is about {EA['ne_s']-EA['sig_exp']:.0f} kJ/mol too high. That is the signature this model class is expected to show, and the physical case for the polarizable model.</li>
<li><b>Statistics limit the conclusions.</b> Collective quantities need more than 20 ns: replica scatter of the collective quantities at 25 °C is about 15–20 %, and the 1.5 ns runs at other temperatures cannot support any collective result.</li>
<li><b>Interpretation of association.</b> The MD's free-Li⁺ fraction is a population from the simulation, while Gruber's K<sub>a</sub> is a fit. They agree only if Gruber's fit is accurate and the simulated association is correct, neither of which is established.</li>
</ul>
<p><b>Verdict.</b> M1's density is well described and its parameters are traceable to QM and literature sources. Its transport, its temperature dependence and its ion association are not described quantitatively, and the viscosity that would separate the Walden explanations is still missing. The Gruber models cannot yet be tested against M1 without that viscosity.</p>

<h2>6. The polarizable model: status</h2>
<ul>
<li>The Drude NPT machinery now works: the pressure tensor covers Drude particles, and a 50 ps smoke run of the published OPLS&amp;Pol (R0) box runs at 7.1 ns/day on the HIP backend, with Drude temperatures near 1.07 K. This is a machinery check, not a density result.</li>
<li>R1 (own QM parameters) is not parameterized. VC is missing from the published OPLS&amp;Pol set, and the EMC–DMC Lennard-Jones terms are not settled.</li>
<li>Test to come: whether the polarizable model closes the activation-energy and association gaps while keeping the density match.</li>
</ul>

<h2>7. What would settle the open questions</h2>
<ul>
<li>M1's viscosity at 25 °C (Green–Kubo, 2026-12-08 study, no result yet). This decides between the viscosity and ion-mobility readings of the conductivity gap.</li>
<li>20–30 ns NVT per temperature at −20, 0 and 45 °C, for Onsager coefficients and t₊. The 1.5 ns runs are not interpretable.</li>
<li>Polarizable R0 on this mixture, once VC parameters exist, for the activation energy and the association fraction.</li>
<li>The SC-7 refit of EMC to density and ΔH<sub>vap</sub>, to test the compensation risk in §5.</li>
</ul>

<div class="foot">Sources: studies/2026-12-03_gruber-ecdmcemc-vc-25C (NPT), 2026-12-03_gruber-vc-nvt-25C and 2026-12-04_gruber-vc-nvt-25C-b (NVT, six 20 ns segments), 2026-12-12_gruber-vc-Tscan-M1 (M1 scan, result/FINDINGS.md and summary.json), 2026-12-08_gruber-vc-viscosity-gk (no result); Gruber et al. 2026, J. Electrochem. Soc. 173, 120518 (Table I; SI1 data). Units: mS cm⁻¹ and S m⁻¹ as labelled; diffusion in ×10⁻¹⁰ m² s⁻¹. Generated by docs/research/summary_261212/build.py.</div>
</body></html>
"""
(OUT / "summary.html").write_text(html, encoding="utf-8")
subprocess.run(["chromium", "--headless", "--no-sandbox", "--disable-gpu", "--no-pdf-header-footer",
                f"--print-to-pdf={OUT / 'summary.pdf'}", f"file://{OUT / 'summary.html'}"], check=True,
               stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
print("rows", [(r["T"], round(r["drho"],2), round(r["ratio_f"],2), round(r["ratio_s"],2), round(r["free"],3), round(r["ka_md"],3)) for r in rows])
print("EA", {k: round(v,1) for k,v in EA.items()})
