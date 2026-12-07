"""Build the summary of the Gruber-electrolyte dynamics at 25 C (out/summary.html and summary.pdf in this folder).

    HDF5_USE_FILE_LOCKING=FALSE ucmd-analysis/.venv/bin/python docs/research/summary_260412/build.py

System: 1 M LiPF6 in EC:DMC:EMC 30:35:35 vol % + 1.5 wt % VC, model M1 + VC (ADR 0009/0014, VC from LigParGen 3.0.1), zeta 0.75.
Sources, all read here: studies/2026-12-03_gruber-ecdmcemc-vc-25C (NPT, status.json, thermo.tsv, trajectory masses), chain/{dthalf,tcom}.json,
studies/2026-12-03_gruber-vc-nvt-25C and its second batch studies/2026-12-04_gruber-vc-nvt-25C-b (driver.log and the per-segment transport,
Yeh-Hummer and Stefan-Maxwell files in result/), and the experimental
SI CSV of Gruber 2026 (../Lit). No result number is typed into the text. Preliminary: see the 'Status' box.
"""

from __future__ import annotations

import io
import json
import math
import os
import shutil
import statistics as st
import subprocess
import sys
from datetime import date, datetime
from pathlib import Path

import h5py
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
NPT = ROOT / "studies/2026-12-03_gruber-ecdmcemc-vc-25C"
NVT = ROOT / "studies/2026-12-03_gruber-vc-nvt-25C"
NVT_B = ROOT / "studies/2026-12-04_gruber-vc-nvt-25C-b"  # same packages and T_set, new velocity seed
CSV = ROOT.parent / "Lit/Gruber_2026_J._Electrochem._Soc._173_120518_SI1.csv"
V1 = ROOT / "studies/2026-11-28_v1-viscosity-gk/result/viscosity.json"  # the model's own η (M1, EC:EMC, not this mix)
OUT = HERE / os.environ.get("UCMD_SUMMARY_OUT", "out")  # e.g. UCMD_SUMMARY_OUT=out1 keeps the earlier build
OUT.mkdir(exist_ok=True)
NA = 6.02214076e23
KB = 1.380649e-23

# ---- experiment: Gruber 2026 SI, 25 C and 1 M ----
exp = None
for line in CSV.read_text().splitlines():
    if line.startswith(("#", "T_degC")):
        continue
    f = line.split(",")
    if float(f[0]) == 25 and float(f[1]) == 1.0:
        exp = {"eta_mPas": float(f[2]), "rho": float(f[3]), "sigma_S_m": float(f[5]) / 10, "sigma_sd_S_m": float(f[6]) / 10}
assert exp, "no 25 C, 1 M row in the CSV"

# ---- NPT: densities ----
def rd(path):
    with open(path) as fh:
        names = fh.readline().lstrip("# ").strip().split("\t")
        rows = np.loadtxt(fh)
    return {n: rows[:, i] for i, n in enumerate(names)}

npt = []
for k in (1, 2, 3):
    run = NPT / f"runs/gruber_vc_s{k}/T25C"
    th = rd(run / "out/thermo.tsv")
    with h5py.File(run / "out/trajectory.h5", "r") as h:
        mass = float(h["particles/all/mass"][:].sum())
        natoms = len(h["particles/all/mass"])
    t, v = th["time_ps"], th["volume_nm3"]
    rho = mass / NA / (v * 1e-21)
    m = t >= t[-1] - 500
    st_json = json.loads((run / "status.json").read_text())
    wall = (datetime.fromisoformat(st_json["finished"]) -
            datetime.fromisoformat(st_json["started"])).total_seconds() / 60
    npt.append({"k": k, "t": t, "rho": rho, "V": float(v[m].mean()), "rho_mean": float(rho[m].mean()),
                "rho_sd": float(rho[m].std()), "wall_min": wall, "atoms": natoms,
                "T_mean": float(th["temperature_K"][m].mean()), "P_mean": float(th["pressure_bar"][m].mean())})
rho_all = [r["rho_mean"] for r in npt]
rho_m, rho_sem = st.mean(rho_all), st.stdev(rho_all) / math.sqrt(3)
rho_dev = 100 * (rho_m / exp["rho"] - 1)

dth = json.loads((NPT / "chain/dthalf.json").read_text())
tcom = json.loads((NPT / "chain/tcom.json").read_text())
temps = json.loads((NVT / "temperatures.json").read_text())

# ---- NVT segments: batch a (seed 20261230) and batch b (seed 20261231), one 20 ns run per NPT packing each ----
SEGS = [(f"a{k}", NVT / "result", f"s{k}") for k in (1, 2, 3)] + [(f"b{k}", NVT_B / "result", f"s{k}_b") for k in (1, 2, 3)]
SEGS = [g for g in SEGS if (g[1] / f"transport_{g[2]}_formal.txt").exists()]
NSEG = len(SEGS)
LABELS = [g[0] for g in SEGS]
NW = {3: "three", 4: "four", 5: "five", 6: "six"}.get(NSEG, str(NSEG))
TKEYS = ["D_Li_m2_per_s", "D_PF6_m2_per_s", "D_EC_m2_per_s", "D_DMC_m2_per_s", "D_EMC_m2_per_s", "D_VC_m2_per_s",
         "kappa_S_per_m", "kappa_NE_S_per_m", "ionicity", "t_plus_COM", "t_plus_SOL"]

def combine(ch):
    """mean and s.e. over segments (n-1 variance) of the first-pass transport files of one charge convention."""
    docs = [json.loads((d / f"transport_{t}_{ch}.txt").read_text()) for _, d, t in SEGS]
    out = {}
    for key in TKEYS:
        v = [x[key]["mean"] for x in docs]
        out[key] = {"mean": st.mean(v), "sem_replicas": st.stdev(v) / math.sqrt(len(v)), "per_replica": v}
    out["c_e_mol_per_L"] = [x["_meta"]["frames"]["c_e_mol_per_L"] for x in docs]
    return out

comb = {ch: combine(ch) for ch in ("formal", "scaled")}

def batch_mean(key, b):
    v = [x for lab, x in zip(LABELS, comb["formal"][key]["per_replica"]) if lab[0] == b]
    return st.mean(v) if v else float("nan")

tcoms = [json.loads((NPT / f"chain/{n}.json").read_text()) for n in ("tcom", "tcom_s2", "tcom_s3") if (NPT / f"chain/{n}.json").exists()]

def over_replicas(files, key):
    """mean, s.e. over replicas (n-1 variance) and per-replica values of one key of per-replica JSON files."""
    v = [json.loads(f.read_text())[key]["mean"] for f in files]
    return {"mean": st.mean(v), "sem_replicas": st.stdev(v) / math.sqrt(len(v)), "per_replica": v}

yh_files = [d / f"transport_{t}_yh.txt" for _, d, t in SEGS if (d / f"transport_{t}_yh.txt").exists()]
sm_files = [d / f"stefan_maxwell_{t}.json" for _, d, t in SEGS if (d / f"stefan_maxwell_{t}.json").exists()]
have_second = len(yh_files) == NSEG and len(sm_files) == NSEG

# ---- NVT timing from the driver log ----
def walls(study, prefix):
    """wall hours per finished run from the driver log (the last start of a run counts, so a restarted run gives its restart only)."""
    starts, ends = {}, {}
    for ts, msg in (l.split(None, 1) for l in (study / "logs/driver.log").read_text().splitlines()):
        d = datetime.fromisoformat(ts)
        if " run gruber_vc_s" in " " + msg:
            starts[msg.split()[-1].split("/")[0]] = d
        if msg.endswith(": done"):
            ends[msg.split("/")[0]] = d
    return {prefix + k[-1]: (ends[k] - starts[k]).total_seconds() / 3600 for k in ends}

nvt_wall = {k: v for k, v in {**walls(NVT, "a"), **walls(NVT_B, "b")}.items() if k in LABELS}

# ---- figures ----
def svg(fig) -> str:
    buf = io.StringIO()
    fig.savefig(buf, format="svg", bbox_inches="tight")
    plt.close(fig)
    s = buf.getvalue()
    return s[s.index("<svg"):]

plt.rcParams.update({"font.size": 8, "axes.spines.top": False, "axes.spines.right": False})
col = ["#2a78d6", "#d6672a", "#3a9a5c"]
fig, ax = plt.subplots(figsize=(6.2, 2.5))
for r, c in zip(npt, col):
    ax.plot(r["t"] / 1000, r["rho"], color=c, lw=0.7, label=f"replica {r['k']}")
ax.axhline(exp["rho"], color="k", ls="--", lw=0.8, label="experiment (Gruber 2026 SI)")
ax.set_xlabel("time (ns)"); ax.set_ylabel("density (g/cm³)"); ax.legend(frameon=False, ncol=4, loc="upper right")
ax.set_ylim(rho_m - 0.02, rho_m + 0.02)
fig_rho = svg(fig)

species = ["Li", "PF6", "EC", "DMC", "EMC", "VC"]
fig, ax = plt.subplots(figsize=(6.2, 2.5))
x = np.arange(len(species))
segcol = [col[int(lab[1]) - 1] for lab in LABELS]  # colour = NPT packing; batch b lighter
segalpha = [1.0 if lab[0] == "a" else 0.45 for lab in LABELS]
w = 0.84 / NSEG
for j, lab in enumerate(LABELS):
    ax.bar(x + (j - (NSEG - 1) / 2) * w, [comb["formal"][f"D_{s}_m2_per_s"]["per_replica"][j] * 1e10 for s in species], w * 0.95,
           color=segcol[j], alpha=segalpha[j], label=lab)
ax.set_xticks(x); ax.set_xticklabels(["Li⁺", "PF₆⁻", "EC", "DMC", "EMC", "VC"])
ax.set_ylabel("D (10⁻¹⁰ m²/s)"); ax.legend(frameon=False, ncol=NSEG)
fig_d = svg(fig)

fig, axs = plt.subplots(1, 3, figsize=(6.4, 2.2))
for ax, key, lab in zip(axs, ("kappa_S_per_m", "ionicity", "t_plus_COM"), ("κ Onsager, formal (S/m)", "ionicity", "t₊ (centre-of-mass frame)")):
    v = comb["formal"][key]["per_replica"]
    xs = list(range(1, NSEG + 1))
    for xi, vi, ci, ai in zip(xs, v, segcol, segalpha):
        ax.scatter([xi], [vi], color=ci, alpha=ai, zorder=3)
    ax.axhline(comb["formal"][key]["mean"], color="k", lw=0.8)
    ax.set_xticks(xs); ax.set_xticklabels(LABELS); ax.set_xlabel("segment"); ax.set_ylabel(lab)
    ax.set_ylim(0, max(v) * 1.25)
axs[0].axhline(exp["sigma_S_m"], color="#c0392b", ls="--", lw=0.8)
axs[0].text(1.05, exp["sigma_S_m"] * 0.93, "experiment", color="#c0392b", fontsize=7)
axs[0].set_ylim(0, exp["sigma_S_m"] * 1.2)
fig.tight_layout()
fig_k = svg(fig)

# ---- numbers for the text ----
c = comb["formal"]; cs = comb["scaled"]
def pm(d, f="{:.3g}", s=1.0):
    return f"{f.format(d['mean'] * s)} ± {f.format(d['sem_replicas'] * s)}"
kap = c["kappa_S_per_m"]["mean"]; kap_ne = c["kappa_NE_S_per_m"]["mean"]
kap_dev = 100 * (kap / exp["sigma_S_m"] - 1); kap_ne_dev = 100 * (kap_ne / exp["sigma_S_m"] - 1)
kap_sc_dev = 100 * (cs["kappa_S_per_m"]["mean"] / exp["sigma_S_m"] - 1)
ce = st.mean(c["c_e_mol_per_L"])
L = float(np.cbrt(st.mean(r["V"] for r in npt)))  # nm
T0 = temps["T0_K"]
yh = 2.837297 * KB * T0 / (6 * math.pi * exp["eta_mPas"] * 1e-3 * L * 1e-9)  # m2/s, with the experimental eta
atoms = npt[0]["atoms"]
v1 = json.loads(V1.read_text())
v1m, v1e = v1["m1"], v1["emc"]
yh_v1 = yh / v1m["ratio_to_reference"]  # the same correction if this model's η were as high relative to experiment as V-1's 1 M box
d_rel = [100 * c[f"D_{s}_m2_per_s"]["sem_replicas"] / c[f"D_{s}_m2_per_s"]["mean"] for s in species]
tc_vals = [t["T_com_K"] for t in tcoms]

def row(name, key, scale=1e10):
    v = c[key]
    return f"<tr><td>{name}</td><td class='n'>{pm(v, '{:.3f}', scale)}</td><td class='n'>{', '.join(f'{x * scale:.3f}' for x in v['per_replica'])}</td></tr>"

yh_html = sm_html = ""
if have_second:
    ey = exp["eta_mPas"]
    def yrow(name, key):
        v = over_replicas(yh_files, f"D_{key}_YH_m2_per_s"); v0 = c[f"D_{key}_m2_per_s"]
        return (f"<tr><td>{name}</td><td class='n'>{pm(v0, '{:.3f}', 1e10)}</td><td class='n'>{pm(v, '{:.3f}', 1e10)}</td>"
                f"<td class='n'>{100 * (v['mean'] / v0['mean'] - 1):+.0f} %</td></tr>")
    yh_html = (f"<p><b>Finite-size correction (Yeh–Hummer).</b> D<sub>∞</sub> = D<sub>PBC</sub> + k<sub>B</sub>Tξ/(6πηL), ξ = 2.837297, cubic box, "
               f"with the <i>measured</i> viscosity η = {ey:.3f} mPa s (Gruber 2026 SI1, 25 °C, 1 M) as an input. Same trajectories, same fit window. "
               f"<b>This is an upper bound of the correction:</b> the correction belongs to the simulated fluid, and the model's own η is not the measured one. "
               f"V-1 measured it by Green–Kubo for the same force field (M1) in 1 M LiPF₆ EC:EMC at 20 °C: {v1m['eta_mPa_s']:.1f} ± {v1m['eta_sd_mPa_s']:.1f} mPa s, "
               f"{v1m['ratio_to_reference']:.1f}× the measured {v1m['eta_ref_mPa_s']:.2f} (pure EMC: {v1e['ratio_to_reference']:.1f}×). If this electrolyte's model η is as high relative to "
               f"experiment, the correction is {yh_v1 * 1e10:.2f} instead of {yh * 1e10:.2f}×10⁻¹⁰ m²/s. The η of this mix has not been simulated; the column is kept for comparison with work that corrects with the measured η.</p>"
               "<table><tr><th>species</th><th class='n'>D as simulated (10⁻¹⁰ m²/s)</th><th class='n'>D corrected (10⁻¹⁰ m²/s)</th><th class='n'>change</th></tr>"
               + "".join(yrow(n, k) for n, k in [("Li⁺", "Li"), ("PF₆⁻", "PF6"), ("EC", "EC"), ("DMC", "DMC"), ("EMC", "EMC"), ("VC", "VC")])
               + "</table>")
    def smrow(a, b, na, nb, f):
        key = f"inv_D_SM_{a}_{b}_s_per_m2"  # 1/Đ: Đ itself has a pole where the friction changes sign
        vs = [json.loads(p.read_text())[key]["mean"] * 1e-10 for p in f]  # (1e-10 m2/s)^-1
        m, e = st.mean(vs), st.stdev(vs) / math.sqrt(len(vs))
        dtxt = f"{1 / m:.2f}" if abs(m) > 2 * e else "undetermined (1/Đ within 2 s.e. of 0)"
        return (f"<tr><td>{na}–{nb}</td><td class='n'>{m:.3f} ± {e:.3f}</td><td class='n'>{', '.join(f'{x:.3f}' for x in vs)}</td>"
                f"<td class='n'>{dtxt}</td></tr>")
    sm_html = ("<p><b>Stefan–Maxwell diffusivities</b> Đ<sub>ij</sub> (pseudo-ternary: Li⁺, PF₆⁻, solvent as one species of mass-averaged mass), from the Onsager matrix of all species "
               "projected on Σ M<sub>i</sub>L<sub>ij</sub> = 0 and inverted exactly (ucmd-analysis, tested by round trip on random Đ<sub>ij</sub>). μ per molecule, barycentric frame; "
               "Đ<sub>ij</sub> passes through a pole where the pair friction changes sign, so the table averages the friction 1/Đ<sub>ij</sub> (the well-behaved quantity) and gives Đ<sub>ij</sub> = 1/⟨1/Đ<sub>ij</sub>⟩ only where that is nonzero beyond twice its error. A negative 1/Đ means no net pair friction beyond what the other two pairs explain.</p>"
               f"<table><tr><th>pair</th><th class='n'>1/Đ ((10⁻¹⁰ m²/s)⁻¹), mean ± s.e. over segments</th><th class='n'>per segment ({', '.join(LABELS)})</th><th class='n'>Đ (10⁻¹⁰ m²/s)</th></tr>"
               + smrow("Li", "PF6", "Li⁺", "PF₆⁻", sm_files) + smrow("Li", "solvent", "Li⁺", "solvent", sm_files)
               + smrow("PF6", "solvent", "PF₆⁻", "solvent", sm_files) + "</table>")

body = f"""
<h1>LiPF₆ in EC:DMC:EMC with VC at 25 °C: first dynamics of the Gruber electrolyte</h1>
<p class="subtitle">Density and electrochemical transport from {NW} 20 ns NVT segments, against the measurements of Gruber et al. (2026)</p>
<div class="meta">UnitcellMD · {date.today().isoformat()} · <b>Preliminary.</b> {NW.capitalize()} NVT segments (two batches from three NPT packings) of one state point (1 M, 25 °C) on the open model
(M1 + VC, ζ = 0.75). Built from the files named in <code>build.py</code>; no result number is typed into this text.</div>

<div class="box"><h2>Summary</h2><ul>
<li><b>Density: right.</b> {rho_m:.4f} ± {rho_sem:.4f} g/cm³ (3 NPT replicas, last 500 ps) against {exp['rho']:.5f} g/cm³ measured at 25 °C and 1 M:
{rho_dev:+.2f} %. The simulated concentration is {ce:.3f} M, not exactly 1 M, which makes the comparison slightly generous.</li>
<li><b>Conductivity: low.</b> κ from the Onsager coefficients (formal charges, the convention comparable to a measurement) is {pm(c['kappa_S_per_m'], '{:.2f}')} S/m
against {exp['sigma_S_m']:.3f} S/m measured: {kap_dev:+.0f} %. The Nernst–Einstein value {pm(c['kappa_NE_S_per_m'], '{:.2f}')} S/m is {kap_ne_dev:+.0f} %.
With the scaled ion charges (ζ = 0.75) κ is {cs['kappa_S_per_m']['mean']:.2f} S/m ({kap_sc_dev:+.0f} %), which is the number of the model's own charges and not comparable to the measurement.</li>
<li><b>Diffusion</b> is the best-determined result (s.e. {min(d_rel):.0f}–{max(d_rel):.0f} % of the mean): D(Li⁺) = {pm(c['D_Li_m2_per_s'], '{:.2f}', 1e10)}, D(PF₆⁻) = {pm(c['D_PF6_m2_per_s'], '{:.2f}', 1e10)} ×10⁻¹⁰ m²/s.
Li⁺ is the slowest species, so the cation carries t₊ = {pm(c['t_plus_COM'], '{:.2f}')} (centre-of-mass frame) with a large scatter between segments.</li>
<li><b>Temperature protocol held.</b> The thermostat target {temps['T_set_K']:.2f} K was lowered by (2/3)·ΔT_half = {(T0 - temps['T_set_K']):.2f} K (ADR 0020, ΔT_half = {dth['dT_half_K']:.2f} K measured);
the molecule centres then sit at {', '.join(f"{t['T_com_K']:.2f} ± {t['T_com_stderr_K']:.2f}" for t in tcoms)} K against T₀ = {T0:.2f} K (check on each of the {len(tcoms)} packings, 1 ns each).</li>
<li><b>Why κ is low</b> is not settled here. In the related EC:EMC electrolyte the same force field's viscosity is {v1m['ratio_to_reference']:.1f}× the measured one (V-1, trial T4: "the solvent is too viscous"),
which would slow every species; a simulated η of this mix would show whether the same holds here.</li>
<li><b>Not yet:</b> IR and Raman spectra (designed, awaiting approval), a simulated viscosity of this mix, other temperatures. See "Open".</li>
</ul></div>

<h2>1. System and protocol</h2>
<ul>
<li><b>Electrolyte:</b> 1 M LiPF₆ in EC:DMC:EMC 30:35:35 vol % with 1.5 wt % VC: 91 LiPF₆, 374 EC, 345 DMC, 281 EMC, 19 VC, {atoms} atoms, box edge {L:.2f} nm.
Force field: OPLS-AA (EC: Caleman 2012 atom types; DMC, EMC, VC: LigParGen 3.0.1, 1.14*CM1A-LBCC), Li⁺ Jensen–Jorgensen, PF₆⁻ CL&amp;P, ion charges scaled by ζ = 0.75 (ADRs 0009, 0014). No polarizable terms.</li>
<li><b>Statics</b> (ADR 0020): 3 packings, NPT 3 ns at 25 °C, 1 bar, 1 fs, Langevin BAOAB (γ = 1 ps⁻¹) with the Monte-Carlo barostat; density from the last 500 ps.</li>
<li><b>Transport</b> (ADR 0020): NVT 20 ns per segment at the mean NPT volume, 1 fs, Nosé–Hoover chain (τ = 0.1 ps), target {temps['T_set_K']:.3f} K, a frame every 1 ps.
Analysis with T₀ = {T0:.2f} K: first 500 ps skipped, 5 blocks per segment, errors in the summary are the standard error over the {NW} segments.
Batch b restarts each of the three NPT end states with new velocities (seed 20261231 against 20261230), so a<i>k</i> and b<i>k</i> share their starting configuration; with the first 500 ps skipped they are
treated as independent, which makes the errors slightly optimistic if a correlation remains.</li>
<li><b>Hardware:</b> OpenMM 8.5, HIP, mixed precision, one AMD Radeon VII (MI50). NPT {npt[0]['wall_min']:.0f}, {npt[1]['wall_min']:.0f}, {npt[2]['wall_min']:.0f} min per replica; NVT
{', '.join(f'{nvt_wall[k]:.2f}' for k in sorted(nvt_wall))} h per segment ({', '.join(sorted(nvt_wall))}; {sum(nvt_wall.values()):.1f} h in all, one after another on the queue;
b1 counts its restart only, its first attempt ended with a truncated trajectory file).</li>
</ul>

<h2>2. Density</h2>
<figure>{fig_rho}<figcaption><b>NPT density, three replicas.</b> Dashed: measured at 25 °C and 1 M (oscillating U-tube, Gruber 2026 SI1). The simulated electrolyte is
{ce:.3f} M; the measured density rises by about 0.08 g/cm³ per mol/L, so the {100*(ce - 1):.1f} % excess concentration is worth up to {0.0916*(ce-1):+.4f} g/cm³ (slope from the 0.25–1 M data, 20 °C; indicative).</figcaption></figure>
<table><tr><th>replica</th><th class="n">⟨V⟩ last 500 ps (nm³)</th><th class="n">ρ (g/cm³)</th><th class="n">⟨T⟩ displayed (K)</th><th class="n">⟨P⟩ (bar)</th><th class="n">wall (min)</th></tr>
{''.join(f"<tr><td>{r['k']}</td><td class='n'>{r['V']:.2f}</td><td class='n'>{r['rho_mean']:.4f} ± {r['rho_sd']:.4f}</td><td class='n'>{r['T_mean']:.1f}</td><td class='n'>{r['P_mean']:.0f}</td><td class='n'>{r['wall_min']:.0f}</td></tr>" for r in npt)}
<tr><td><b>mean</b></td><td></td><td class="n"><b>{rho_m:.4f} ± {rho_sem:.4f}</b></td><td></td><td></td><td></td></tr>
<tr><td>experiment</td><td></td><td class="n">{exp['rho']:.5f}</td><td></td><td></td><td></td></tr></table>
<p class="note">The displayed temperature is the on-step kinetic temperature, ΔT_half below T₀ for BAOAB at 1 fs; that is expected (ADR 0020). Pressure fluctuates by ±180 bar per frame, the mean is the barostat's.</p>

<h2>3. Transport</h2>
<figure>{fig_d}<figcaption><b>Self-diffusion coefficients per segment</b> (colour: NPT packing; light: batch b). As simulated (no finite-size correction; corrected values in the table below).</figcaption></figure>
<table><tr><th>species</th><th class="n">D (10⁻¹⁰ m²/s), mean ± s.e. over segments</th><th class="n">per segment ({', '.join(LABELS)})</th></tr>
{row('Li⁺', 'D_Li_m2_per_s')}{row('PF₆⁻', 'D_PF6_m2_per_s')}{row('EC', 'D_EC_m2_per_s')}{row('DMC', 'D_DMC_m2_per_s')}{row('EMC', 'D_EMC_m2_per_s')}{row('VC', 'D_VC_m2_per_s')}</table>
{yh_html}
{sm_html}
<figure>{fig_k}<figcaption><b>Collective quantities per segment</b> (black: mean). Red dashed: measured conductivity. The scatter between segments is large at 20 ns.</figcaption></figure>
<table><tr><th>quantity</th><th class="n">mean ± s.e. over segments</th><th class="n">per segment</th><th class="n">measured (25 °C, 1 M)</th></tr>
<tr><td>κ Onsager, formal charges (S/m)</td><td class="n">{pm(c['kappa_S_per_m'], '{:.3f}')}</td><td class="n">{', '.join(f'{x:.3f}' for x in c['kappa_S_per_m']['per_replica'])}</td><td class="n">{exp['sigma_S_m']:.3f} ± {exp['sigma_sd_S_m']:.3f}</td></tr>
<tr><td>κ Nernst–Einstein, formal (S/m)</td><td class="n">{pm(c['kappa_NE_S_per_m'], '{:.3f}')}</td><td class="n">{', '.join(f'{x:.3f}' for x in c['kappa_NE_S_per_m']['per_replica'])}</td><td class="n"></td></tr>
<tr><td>κ Onsager, scaled charges ζ = 0.75 (S/m)</td><td class="n">{pm(cs['kappa_S_per_m'], '{:.3f}')}</td><td class="n">{', '.join(f'{x:.3f}' for x in cs['kappa_S_per_m']['per_replica'])}</td><td class="n">not comparable</td></tr>
<tr><td>ionicity κ/κ_NE</td><td class="n">{pm(c['ionicity'], '{:.2f}')}</td><td class="n">{', '.join(f'{x:.2f}' for x in c['ionicity']['per_replica'])}</td><td class="n"></td></tr>
<tr><td>t₊, centre-of-mass frame</td><td class="n">{pm(c['t_plus_COM'], '{:.2f}')}</td><td class="n">{', '.join(f'{x:.2f}' for x in c['t_plus_COM']['per_replica'])}</td><td class="n"></td></tr>
<tr><td>t₊, solvent frame</td><td class="n">{pm(c['t_plus_SOL'], '{:.2f}')}</td><td class="n">{', '.join(f'{x:.2f}' for x in c['t_plus_SOL']['per_replica'])}</td><td class="n"></td></tr>
<tr><td>viscosity η (mPa s)</td><td class="n">not computed</td><td></td><td class="n">{exp['eta_mPas']:.3f}</td></tr></table>
<p class="note">Batch means, formal charges: κ {batch_mean('kappa_S_per_m', 'a'):.3f} (a) and {batch_mean('kappa_S_per_m', 'b'):.3f} S/m (b);
t₊ (centre-of-mass) {batch_mean('t_plus_COM', 'a'):.2f} (a) and {batch_mean('t_plus_COM', 'b'):.2f} (b).</p>
<p class="note">The measurement is an AC conductivity (EIS), which corresponds to κ with the real charges of the ions, i.e. the formal-charge convention (Lehnert 2025, Eq. 4).
The ζ-scaled κ is what the model's own charges give and is shown for completeness. The Yeh–Hummer correction above uses the measured viscosity; it adds {yh * 1e10:.2f}×10⁻¹⁰ m²/s to every D ({100 * yh / c['D_Li_m2_per_s']['mean']:.0f} % of D(Li⁺)),
an upper bound, since V-1 found the model's η {v1m['ratio_to_reference']:.1f}× too high in EC:EMC ({100 * yh_v1 / c['D_Li_m2_per_s']['mean']:.0f} % of D(Li⁺) at that ratio).
It does not apply to the collective L<sub>ij</sub>, so κ is not corrected, and the box-size study (V-2) is the proper test.</p>

<h2>4. Open</h2>
<ul>
<li><b>Stefan–Maxwell coefficients:</b> coded (analysis A8, <code>ucmd-analyze stefan-maxwell</code>) and shown above for the pseudo-ternary case. The six-species result (solvent resolved) is in
<code>result/stefan_maxwell6_s*.json</code>; for single segments its solvent–solvent entries are noise (mixed signs, errors as large as the values), as expected at 20 ns. Errors here are block-then-segment;
the design's resampling of the whole matrix through the map (median, 16–84 %) is not done yet.</li>
<li><b>IR and Raman spectra:</b> <b>designed, not computed.</b> Both are analysis of a trajectory and belong to ucmd-analysis (A9: IR from the charge-current autocorrelation, with the vibrational density of states
to assign bands; A10: Raman, route chosen under delegation D1 in docs/decisions/delegated-2026-12-03.md, per-molecule QM polarizability derivatives at ωB97X-D/aug-cc-pVDZ), shown in the builder GUI as result tables (B2e).
They need a separate 100 ps segment with positions and velocities every 2 fs and flexible X–H bonds, about 16 GB; the NVT trajectories of this study hold no velocities and are too coarse (1 ps frames), so they cannot be reused.
Fixed charges give band positions of the force field and semi-quantitative IR intensities; the claim of the Raman part is relative band areas and bound/free fractions, not absolute positions.
Awaiting approval of the design and five questions for the author (placement, quantum-correction default, file format of the polarizability derivatives, disk, Stefan–Maxwell reference values).</li>
<li><b>Polarizability in the force field:</b> none. ζ = 0.75 stands in for electronic screening. A Drude model is rung M4 of the force-field strategy, to be tried only after a measured failure of the scaled-charge route, and would be its own phase.</li>
<li><b>Precision of the collective quantities:</b> {NW} 20 ns segments give κ to ±{100 * c['kappa_S_per_m']['sem_replicas'] / kap:.0f} % and t₊ to about ±{100 * c['t_plus_COM']['sem_replicas'] / c['t_plus_COM']['mean']:.0f} %; longer runs or more replicas are needed for a claim on κ.</li>
<li><b>Temperature check</b> covers the {len(tcoms)} packings for 1 ns each (spread {min(tc_vals):.2f}–{max(tc_vals):.2f} K); <b>concentration</b> {ce:.3f} M is not re-tuned to 1 M; the NVT trajectories hold no velocities (queue engine build).</li>
<li><b>Other temperatures</b> (planned): one new study per state point, about {sum(r['wall_min'] for r in npt) / 60:.1f} h NPT + {sum(nvt_wall.values()):.0f} h NVT on one MI50.</li>
</ul>

<h2>References</h2>
<ol class="refs">
<li>M. Gruber, D. Rutz, F. Hofmann, A. Weber, J. Electrochem. Soc. 173, 120518 (2026), supplementary CSV (CC BY 4.0): measured density, viscosity and conductivity of LiPF₆ in EC:DMC:EMC 30:35:35 vol % with 1.5 wt % VC.</li>
<li>T. Lehnert et al., J. Electrochem. Soc. 172, 050523 (2025) and SI: the MD protocol and conductivity convention.</li>
<li>L. S. Dodda et al., Nucleic Acids Res. 45, W331 (2017): LigParGen. C. Caleman et al., J. Chem. Theory Comput. 8, 61 (2012): OPLS-AA EC.</li>
<li>I.-C. Yeh, G. Hummer, J. Phys. Chem. B 108, 15873 (2004): finite-size correction of D.</li>
<li>UnitcellMD V-1, studies/2026-11-28_v1-viscosity-gk (README §6, result/viscosity.json): Green–Kubo viscosity of M1, pure EMC at 25 °C and 1 M LiPF₆ in EC:EMC at 20 °C.</li>
<li>UnitcellMD ADR 0009, 0013, 0014, 0020; studies/2026-12-03_gruber-ecdmcemc-vc-25C (LOG.md), studies/2026-12-03_gruber-vc-nvt-25C and 2026-12-04_gruber-vc-nvt-25C-b.</li>
</ol>
"""

tpl = (ROOT / "docs/research/summary_261126/template.html").read_text()
css = tpl[tpl.index("<style>"): tpl.index("</style>") + len("</style>")]
html = f"<!doctype html><html lang='en'><head><meta charset='utf-8'><title>Gruber electrolyte, 25 °C</title>{css}</head><body>{body}</body></html>"
(OUT / "summary.html").write_text(html)
chrome = shutil.which("chromium") or sys.exit("no chromium; summary.html is written")
subprocess.run([chrome, "--headless", "--disable-gpu", "--no-pdf-header-footer", f"--print-to-pdf={OUT / 'summary.pdf'}",
                f"file://{OUT / 'summary.html'}"], check=True, capture_output=True)
print("wrote", OUT / "summary.pdf")
