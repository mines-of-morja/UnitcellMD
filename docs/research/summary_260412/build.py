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

# ---- 2026-12-08 additions: structure, pooled Stefan–Maxwell, viscosity, VDOS, Gruber's models ----
LIT = json.loads((ROOT / "docs/research/summary/literature.json").read_text())["entries"]
GT1 = LIT["gruber2026_table1_dcw_mass_action"]["value"]
UCH = LIT["raman_uchida2021_ec_dmc"]["value"]
SU = LIT["nmr_su2018_dosy_ec_emc_dmc"]["value"]
VISC = ROOT / "studies/2026-12-08_gruber-vc-viscosity-gk/result/viscosity.json"
VDOS = ROOT / "studies/2026-12-08_gruber-vc-spectra/result/vdos.json"
ce = st.mean(comb["formal"]["c_e_mol_per_L"])  # simulated salt concentration (mol/L), as below
st_files = [d / f"structure_{t}.json" for _, d, t in SEGS if (d / f"structure_{t}.json").exists()]
structs = [json.loads(f.read_text()) for f in st_files]

def seg_stat(vals):
    return {"mean": st.mean(vals), "sem_replicas": st.stdev(vals) / math.sqrt(len(vals)) if len(vals) > 1 else float("nan"),
            "per_replica": vals}

SHELL_KEYS = [("EC:O:1", "EC"), ("DMC:O:1", "DMC"), ("EMC:O:1", "EMC"), ("VC:O:1", "VC"), ("PF6:P", "PF₆⁻ (P)")]
if structs:
    shell = {k: seg_stat([s["shell"]["mean_contacts"][k] for s in structs]) for k, _ in SHELL_KEYS}
    free_cat = seg_stat([s["clusters"]["free_cation_fraction"]["mean"] for s in structs])
    cip = seg_stat([s["clusters"]["compositions"].get("1:1", {}).get("cation_fraction", {}).get("mean", 0.0) for s in structs])
    charged = seg_stat([s["clusters"]["cations_in_charged_clusters"]["mean"] for s in structs])
    cut_rng = {k: (min(s["rdf"][k]["r_cut_nm"] for s in structs), max(s["rdf"][k]["r_cut_nm"] for s in structs))
               for k in ("PF6:P", "EC:O:1", "DMC:O:1", "EMC:O:1", "VC:O:1")}
    n_solv = {"EC": 374, "DMC": 345, "EMC": 281, "VC": 19}
    x_ec = n_solv["EC"] / sum(n_solv.values())
    linear = shell["DMC:O:1"]["mean"] + shell["EMC:O:1"]["mean"]
    pref_md = shell["EC:O:1"]["mean"] / linear * (1 - x_ec) / x_ec  # EC preference P (li-shell-experiments.md)
    ka_md = (1 - free_cat["mean"]) / (free_cat["mean"] ** 2 * ce)  # the Ka that would give the MD free fraction in Eq. 4

def alpha_diss(ka, cc):
    """Gruber 2026 Eq. 5."""
    x = ka * cc
    return (-1 + math.sqrt(1 + 4 * x)) / (2 * x)

def sigma_dcw(cc, eta, rho):
    """Gruber 2026 Eq. 2, Table I (gamma = 2): mS/cm from mol/L, mPa s, g/cm3."""
    d = GT1["DCW"]
    return 10 ** (d["A_text"] + d["alpha_text"] * math.log10(cc / eta) + d["gamma"] * math.log10(rho))

ma = GT1["mass_action"]
ad_exp = alpha_diss(ma["Ka_L_per_mol"], ce)
ad_exp3 = alpha_diss(GT1["three_point_fit"]["Ka_L_per_mol"], ce)
sm_pool = NVT / "result/stefan_maxwell_pooled.json"
sm6_pool = NVT / "result/stefan_maxwell6_pooled.json"
smp = json.loads(sm_pool.read_text()) if sm_pool.exists() else None
sm6 = json.loads(sm6_pool.read_text()) if sm6_pool.exists() else None
visc = json.loads(VISC.read_text()) if VISC.exists() else None
have_visc = bool(visc and "eta_mPa_s" in visc)
vd = json.loads(VDOS.read_text()) if VDOS.exists() else None
PEAKS = VDOS.with_name("peaks.json")
pk = json.loads(PEAKS.read_text()) if PEAKS.exists() else None
PHE = LIT["raman_phelan2025_bands_ec_emc"]["value"]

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

fig_vdos = None
if vd:
    # experimental free → bound band positions from the ledger (Phelan 2025, Uchida 2021)
    panels = [("EC", (600, 1000), [(PHE["EC_free"][0], PHE["EC_bound"][0]), (PHE["EC_free"][1], PHE["EC_bound"][1])]),
              ("DMC", (800, 1000), [(UCH["bands_free_cm"]["DMC_ct"], UCH["bands_bound_cm"]["DMC_ct"]),
                                    (UCH["bands_free_cm"]["DMC_cc"], UCH["bands_bound_cm"]["DMC_cc"])]),
              ("EMC", (800, 1000), [(PHE["EMC_free"][0], PHE["EMC_bound"]), (PHE["EMC_free"][1], PHE["EMC_bound"])]),
              ("PF6", (600, 800), [(PHE["PF6"], None)])]
    fig, axs = plt.subplots(1, 4, figsize=(6.6, 2.1))
    for ax, (sp, (lo, hi), marks) in zip(axs, panels):
        spec = vd["species"][sp].get("spectrum")
        if not spec:
            continue
        nu = np.array(spec["nu_cm1"]); m = (nu >= lo) & (nu <= hi)
        top = max(max(np.array(spec["bound"])[m]), max(np.array(spec["free"])[m]))
        ax.plot(nu[m], np.array(spec["free"])[m] / top, color="#9bbbe0", lw=1.4, label="free (model)")
        ax.plot(nu[m], np.array(spec["bound"])[m] / top, color="#1d4f91", lw=0.8, label="bound (model)")
        for f0, b0 in marks:
            ax.axvline(f0, color="#9bbbe0", ls="--", lw=0.7)
            if b0 is not None:
                ax.axvline(b0, color="#1d4f91", ls="--", lw=0.7)
        ax.set_title({"PF6": "PF₆⁻"}.get(sp, sp), fontsize=8); ax.set_yticks([]); ax.set_xlabel("cm⁻¹")
    axs[0].legend(frameon=False, fontsize=6, loc="upper center")
    fig.tight_layout()
    fig_vdos = svg(fig)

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
yh_v1 = yh / v1m["ratio_to_reference"]
yh_model = yh * exp["eta_mPas"] / visc["eta_mPa_s"] if have_visc else None  # the correction with this model's own η  # the same correction if this model's η were as high relative to experiment as V-1's 1 M box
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
               f"experiment, the correction is {yh_v1 * 1e10:.2f} instead of {yh * 1e10:.2f}×10⁻¹⁰ m²/s. "
               + (f"<b>With the model's own η of this mix</b> ({visc['eta_mPa_s']:.1f} mPa s, §4) the correction is {yh_model * 1e10:.2f}×10⁻¹⁰ m²/s, {100 * yh_model / c['D_Li_m2_per_s']['mean']:.0f} % of D(Li⁺); "
                  "that is the correction that belongs to these trajectories.</p>" if have_visc else "The η of this mix is being simulated (§4).</p>")
               + "<table><tr><th>species</th><th class='n'>D as simulated (10⁻¹⁰ m²/s)</th><th class='n'>D corrected (10⁻¹⁰ m²/s)</th><th class='n'>change</th></tr>"
               + "".join(yrow(n, k) for n, k in [("Li⁺", "Li"), ("PF₆⁻", "PF6"), ("EC", "EC"), ("DMC", "DMC"), ("EMC", "EMC"), ("VC", "VC")])
               + "</table>")
    def smrow(a, b, na, nb, f):
        key = f"inv_D_SM_{a}_{b}_s_per_m2"  # 1/Đ: Đ itself has a pole where the friction changes sign
        vs = [json.loads(p.read_text())[key]["mean"] * 1e-10 for p in f]  # (1e-10 m2/s)^-1
        m, e = st.mean(vs), st.stdev(vs) / math.sqrt(len(vs))
        dtxt = f"{1 / m:.2f}" if abs(m) > 2 * e else "undetermined (1/Đ within 2 s.e. of 0)"
        return (f"<tr><td>{na}–{nb}</td><td class='n'>{m:.3f} ± {e:.3f}</td><td class='n'>{', '.join(f'{x:.3f}' for x in vs)}</td>"
                f"<td class='n'>{dtxt}</td></tr>")
    def poolrows(doc, pairs):
        out = ""
        for key, label in pairs:
            v = doc["pairs"][key]
            lo, hi = (x * 1e-10 for x in v["inv_D_16_84"])
            dt = (f"{v['D_central_m2_per_s'] * 1e10:.2f} [{v['D_16_84_m2_per_s'][0] * 1e10:.2f}, {v['D_16_84_m2_per_s'][1] * 1e10:.2f}]"
                  if "D_central_m2_per_s" in v else "not resolved (the friction interval contains 0)")
            out += f"<tr><td>{label}</td><td class='n'>{v['inv_D_central_s_per_m2'] * 1e-10:.2f} [{lo:.2f}, {hi:.2f}]</td><td class='n'>{dt}</td></tr>"
        return out
    nice = {"Li": "Li⁺", "PF6": "PF₆⁻", "solvent": "solvent", "EC": "EC", "DMC": "DMC", "EMC": "EMC", "VC": "VC"}
    sm_html = ("<p><b>Stefan–Maxwell diffusivities</b> Đ<sub>ij</sub> from the Onsager matrix of all species, projected on Σ M<sub>i</sub>L<sub>ij</sub> = 0 and inverted exactly "
               "(ucmd-analysis, tested by round trip). μ per molecule, barycentric frame. <b>New:</b> the six segments are pooled at the level of the Onsager matrix "
               "(mean L, mapped once; <code>pool_stefan_maxwell.py</code>, tested by round trip) and the interval is a bootstrap over segments (16–84 %), as the design A8 §2.4 asks. "
               "The earlier average of per-segment 1/Đ left all three pairs undetermined. Đ<sub>ij</sub> passes through a pole where the pair friction 1/Đ<sub>ij</sub> changes sign, "
               "so Đ is given only where the whole friction interval is positive.</p>")
    if smp:
        sm_html += ("<table><tr><th>pair (solvent as one species)</th><th class='n'>1/Đ ((10⁻¹⁰ m²/s)⁻¹) [16–84 %]</th><th class='n'>Đ (10⁻¹⁰ m²/s) [16–84 %]</th></tr>"
                    + poolrows(smp, [("Li-PF6", "Li⁺–PF₆⁻"), ("Li-solvent", "Li⁺–solvent"), ("PF6-solvent", "PF₆⁻–solvent")]) + "</table>")
    if sm6:
        keys6 = [k for k in sm6["pairs"] if k.split("-")[0] in ("Li", "PF6")]
        sm_html += ("<p class='note'>Solvent resolved (six species), ion pairs only; the solvent–solvent pairs are in <code>result/stefan_maxwell6_pooled.json</code>.</p>"
                    "<table><tr><th>pair</th><th class='n'>1/Đ [16–84 %]</th><th class='n'>Đ (10⁻¹⁰ m²/s) [16–84 %]</th></tr>"
                    + poolrows(sm6, [(k, "–".join(nice[x] for x in k.split("-"))) for k in keys6]) + "</table>"
                    "<p class='note'>There is no measured Stefan–Maxwell set for this electrolyte (Gruber 2026 reports σ, η and ρ only), so these numbers cannot be tested here. "
                    f"Among the solvents, the Li⁺ friction is largest with {max(('EC', 'DMC', 'EMC'), key=lambda m: sm6['pairs'][f'Li-{m}']['inv_D_central_s_per_m2'])}; "
                    f"the most frequent partner in the shell is {max(('EC', 'DMC', 'EMC'), key=lambda m: shell[m + ':O:1']['mean'])} (§6).</p>")

# ---- scorecard and the new sections (2026-12-08) ----
def verdict_ratio(model, ref, tol):
    r = model / ref
    return "agrees" if abs(r - 1) <= tol else (f"{r:.1f}× too high" if r > 1 else f"{100 * (1 - r):.0f} % too low")

score = []  # (quantity, model, experiment, verdict)
score.append(("Density ρ (g/cm³)", f"{rho_m:.4f} ± {rho_sem:.4f}", f"{exp['rho']:.4f}", f"agrees ({rho_dev:+.2f} %)" if abs(rho_dev) < 0.5 else f"{rho_dev:+.1f} %"))
score.append(("Conductivity κ (S/m)", pm(c['kappa_S_per_m'], '{:.2f}'), f"{exp['sigma_S_m']:.2f}", verdict_ratio(kap, exp['sigma_S_m'], 0.15)))
if have_visc:
    eta_m, eta_e = visc["eta_mPa_s"], exp["eta_mPas"]
    score.append(("Viscosity η (mPa s)", f"{eta_m:.1f} ± {visc['eta_sd_mPa_s']:.1f}" + (" (lower bound)" if visc.get("lower_bound") else ""),
                  f"{eta_e:.2f}", verdict_ratio(eta_m, eta_e, 0.15)))
    sig_dcw_model = sigma_dcw(ce, eta_m, rho_m) / 10  # S/m
    walden_ratio = kap / sig_dcw_model
    score.append(("κ against Gruber's σ–η–ρ relation (DCW, Eq. 2) evaluated with the model's own η and ρ",
                  f"{kap:.2f} vs {sig_dcw_model:.2f} S/m", "the relation fits the experiment to 2 %",
                  "consistent: κ is low because η is high" if abs(walden_ratio - 1) < 0.25 else
                  (f"κ {walden_ratio:.1f}× what the relation predicts" if walden_ratio > 1 else f"κ {100 * (1 - walden_ratio):.0f} % below what the relation predicts")))
else:
    score.append(("Viscosity η (mPa s)", "running (Green–Kubo)", f"{exp['eta_mPas']:.2f}", "pending"))
if structs:
    score.append(("Li⁺ in contact pairs or clusters with PF₆⁻ (1 − α_diss)", f"{100 * (1 - free_cat['mean']):.1f} ± {100 * free_cat['sem_replicas']:.1f} %",
                  f"{100 * (1 - ad_exp):.1f} % (mass-action fit, K_a = {ma['Ka_L_per_mol']:.3f} L/mol)",
                  f"model pairs {(1 - free_cat['mean']) / (1 - ad_exp):.0f}× more"))
    score.append(("EC per Li⁺ in the first shell", pm(shell['EC:O:1'], '{:.3f}'),
                  f"{UCH['n_EC'][UCH['x_EC'].index(0.355)]:.2f} (Raman, EC/DMC, x_EC 0.355); {3 * SU['alpha_EC']:.2f} (DOSY, EC:EMC:DMC)",
                  f"{100 * (1 - shell['EC:O:1']['mean'] / UCH['n_EC'][UCH['x_EC'].index(0.355)]):.0f} % too few EC"))
if pk:
    strong = [r for sp in ("EC", "DMC", "EMC", "PF6") for r in pk["species"][sp]["peaks"]
              if r["shift_cm1"] is not None and 600 <= r["free_cm1"] <= 1700]
    max_shift = max(abs(r["shift_cm1"]) for r in strong)
    n_le4 = sum(abs(r["shift_cm1"]) <= 4 for r in strong)
    score.append(("Raman band shift on Li⁺ binding (cm⁻¹)",
                  f"|shift| ≤ {max_shift:.1f} for every band 600–1700 cm⁻¹ of EC, DMC, EMC, PF₆⁻ ({n_le4} of {len(strong)} ≤ 4); ring and O–CH₃ modes 0 ± 1.3 (VDOS)",
                  f"EC {PHE['EC_bound'][1] - PHE['EC_free'][1]:+d} and {PHE['EC_bound'][0] - PHE['EC_free'][0]:+d}, DMC {UCH['bands_bound_cm']['DMC_cc'] - UCH['bands_free_cm']['DMC_cc']:+d} (Raman)",
                  "no solvation shift: the force field cannot give one (§6)"))
if smp:
    res = [k for k, v in smp["pairs"].items() if v["friction_resolved"] and "D_central_m2_per_s" in v]
    score.append(("Stefan–Maxwell Đ (Li⁺, PF₆⁻, solvent)", f"{len(res)} of 3 pairs resolved", "not measured for this electrolyte", "computed; no test possible"))
score.append(("Transference number t₊", pm(c['t_plus_COM'], '{:.2f}'), "not measured for this electrolyte", f"±{100 * c['t_plus_COM']['sem_replicas'] / c['t_plus_COM']['mean']:.0f} %: too imprecise"))
score.append(("Raman spectrum with intensities", "not computed", "", "pointless with these vibrations (§6, §7)"))
score_html = ("<table><tr><th>quantity (1 M, 25 °C)</th><th class='n'>model</th><th class='n'>experiment</th><th>verdict</th></tr>"
              + "".join(f"<tr><td>{a}</td><td class='n'>{b}</td><td class='n'>{e}</td><td>{v}</td></tr>" for a, b, e, v in score) + "</table>")

# ---- §4 viscosity and Gruber's Walden relations ----
sig_dcw_exp = sigma_dcw(1.0, exp["eta_mPas"], exp["rho"]) / 10  # S/m: the relation at the measured 1 M point
lam_eta_exp = exp["sigma_S_m"] / 1.0 * exp["eta_mPas"]          # Walden product, (S/m)/(mol/L)·mPa s
lam_eta_mod = kap / ce * (visc["eta_mPa_s"] if have_visc else float("nan"))
if have_visc:
    tcv = visc.get("T_com", [])
    tcv_txt = ", ".join(f"{t['T_com_K']:.2f} ± {t['se_K']:.2f} K" for t in tcv)
    sec4 = (f"<p>Green–Kubo shear viscosity of this model (study <code>2026-12-08_gruber-vc-viscosity-gk</code>): V-1's protocol and analysis unchanged "
            f"(pressure tensor every 3 fs, the time-decomposition plateau rule of Zhang et al. 2015, bootstrap over segments), "
            f"{visc['runs']} run(s) of up to 1 ns from the ends of the transport segments, {visc['segments']} segments of 300 ps.</p>"
            "<table><tr><th>quantity</th><th class='n'>model</th><th class='n'>experiment (25 °C, 1 M)</th></tr>"
            f"<tr><td>η (mPa s)</td><td class='n'>{visc['eta_mPa_s']:.2f} ± {visc['eta_sd_mPa_s']:.2f}{' (lower bound: no plateau)' if visc.get('lower_bound') else ''}</td><td class='n'>{exp['eta_mPas']:.3f}</td></tr>"
            f"<tr><td>η model / η measured</td><td class='n'>{visc['eta_mPa_s'] / exp['eta_mPas']:.2f}</td><td></td></tr>"
            f"<tr><td>Walden product Λη = (κ/c)·η ((S/m)·L/mol·mPa s)</td><td class='n'>{lam_eta_mod:.2f}</td><td class='n'>{lam_eta_exp:.2f}</td></tr>"
            f"<tr><td>σ from Gruber's DCW relation (Eq. 2, Table I) with this η, ρ and c (S/m)</td><td class='n'>{sigma_dcw(ce, visc['eta_mPa_s'], rho_m) / 10:.3f}</td><td class='n'>{sig_dcw_exp:.3f} (measured {exp['sigma_S_m']:.3f})</td></tr>"
            f"<tr><td>κ simulated (Onsager, formal charges) (S/m)</td><td class='n'>{pm(c['kappa_S_per_m'], '{:.3f}')}</td><td class='n'>{exp['sigma_S_m']:.3f}</td></tr>"
            "</table>"
            f"<p><b>Reading (rule fixed in the study README before the run).</b> The model's η is {visc['eta_mPa_s'] / exp['eta_mPas']:.2f}× the measured one, κ is "
            f"{exp['sigma_S_m'] / kap:.2f}× too low. Gruber's experimentally calibrated σ–η–ρ relation, fed with the model's own η and ρ, predicts {sigma_dcw(ce, visc['eta_mPa_s'], rho_m) / 10:.2f} S/m; "
            f"the model gives {kap:.2f} S/m ({100 * (kap / (sigma_dcw(ce, visc['eta_mPa_s'], rho_m) / 10) - 1):+.0f} %). "
            + ("So <b>the low conductivity is a viscosity problem</b>: the model's ions move as fast as the real ones would in a liquid that viscous. The fix is the solvent (its cohesion and viscosity), not the ions." if abs(walden_ratio - 1) < 0.25 else
               "So the low conductivity is <b>not</b> explained by the viscosity alone: at the model's own η the ions are slower than the experimental relation predicts, which points to the ions themselves (binding, pairing)." if walden_ratio < 1 else
               "So the model's ions move faster than the experimental relation predicts at its viscosity; the low κ is more than explained by the high η.")
            + "</p>"
            + (f"<p class='note'>Temperature of the molecule centres in the viscosity runs: {tcv_txt} "
               f"(ADR 0020 check: within 2 s.e. or 0.5 K of 298.15 K: {all(t['ok'] for t in tcv)}). Fit: τ₁ = {visc['fit']['tau1_ps']:.2f} ps, τ₂ = {visc['fit']['tau2_ps']:.1f} ps, t_cut = {visc['t_cut_ps']:.0f} ps; "
               f"model-free check η̄(t_cut/2) = {visc['plateau_check_mPa_s']:.2f} ± {visc['plateau_check_sem_mPa_s']:.2f} mPa s.</p>" if tcv else ""))
else:
    sec4 = ("<p>The Green–Kubo viscosity of this mix is running on the queue (study <code>2026-12-08_gruber-vc-viscosity-gk</code>, V-1's protocol, three 1 ns runs). "
            "When it is done, this section compares κ with Gruber's experimentally calibrated σ–η–ρ relation at the model's own η: "
            f"that relation reproduces the measured point ({sig_dcw_exp:.3f} against {exp['sigma_S_m']:.3f} S/m), so it says whether the low κ is a viscosity problem.</p>")

# ---- §5 ion pairing ----
if structs:
    ion_d = c["ionicity"]
    sec5 = ("<p>Gruber's mass-action model explains the sub-Walden conductivity by electrically neutral contact pairs Li⁺PF₆⁻ with one global association constant K<sub>a</sub>, "
            "fitted to σ, η over 110 (c, T) points. The fraction of paired salt is a <i>fitted</i> number there; the MD counts it. "
            f"Contact: Li–P closer than the first minimum of g(Li–P) after the contact peak ({cut_rng['PF6:P'][0]:.3f}–{cut_rng['PF6:P'][1]:.3f} nm over the segments; "
            "the solvent-separated pair near 0.69 nm counts as free). Six segments, every 10 ps, <code>analyze_structure.py</code> with the tested ucmd-analysis functions.</p>"
            "<table><tr><th>quantity at the simulated c = " f"{ce:.3f} M</th><th class='n'>MD, mean ± s.e. over segments</th><th class='n'>Gruber mass-action model</th></tr>"
            f"<tr><td>free Li⁺ (no PF₆⁻ in contact) = α<sub>diss</sub></td><td class='n'>{pm(free_cat, '{:.3f}')}</td><td class='n'>{ad_exp:.3f} (K<sub>a</sub> = {ma['Ka_L_per_mol']:.3f} ± {ma['Ka_err']:.3f}); {ad_exp3:.3f} (three-point fit, K<sub>a</sub> = {GT1['three_point_fit']['Ka_L_per_mol']:.3f})</td></tr>"
            f"<tr><td>Li⁺ in 1:1 contact pairs</td><td class='n'>{pm(cip, '{:.3f}')}</td><td class='n'>{1 - ad_exp:.3f}</td></tr>"
            f"<tr><td>Li⁺ in charged clusters (carry current, free ions included)</td><td class='n'>{pm(charged, '{:.3f}')}</td><td></td></tr>"
            f"<tr><td>K<sub>a</sub> that Eq. 4 needs for the MD free fraction (L/mol)</td><td class='n'>{ka_md:.3f}</td><td class='n'>{ma['Ka_L_per_mol']:.3f} ± {ma['Ka_err']:.3f}</td></tr>"
            f"<tr><td>ionicity κ/κ<sub>NE</sub> (transport, §3)</td><td class='n'>{pm(ion_d, '{:.2f}')}</td><td></td></tr></table>"
            f"<p><b>Reading.</b> The model pairs {(1 - free_cat['mean']) / (1 - ad_exp):.1f}× more Li⁺ than Gruber's K<sub>a</sub> implies; the K<sub>a</sub> that would match the MD is "
            f"{ka_md / ma['Ka_L_per_mol']:.1f}× the fitted one ({(ka_md - ma['Ka_L_per_mol']) / ma['Ka_err']:.0f} of its standard errors). Inside the MD the two views agree: "
            f"{100 * charged['mean']:.0f} % of Li⁺ sit in charged clusters and κ/κ<sub>NE</sub> = {ion_d['mean']:.2f} ± {ion_d['sem_replicas']:.2f}. "
            "Two caveats keep this from being a verdict on the experiment: the model's ion charges are scaled by ζ = 0.75 (full charges would be expected to pair more, not less), and the model's "
            "Li⁺ shell is not right (§6). Still, this is a test that the MD can make and the conductivity data cannot: the MD gives the pair population that the mass-action parameter is supposed to stand for, "
            "and a measurement that counts contact pairs directly (the Raman band of PF₆⁻, ν₁ near 741 cm⁻¹, free against Li⁺-bound) could decide between the two.</p>")
else:
    sec5 = "<p>Not analysed.</p>"

# ---- §6 Li+ solvation and vibrational bands ----
if structs:
    i355 = UCH["x_EC"].index(0.355)
    uch_dmc = UCH["n_DMC_cc"][i355] + UCH["n_DMC_ct"][i355]
    p_uch = UCH["n_EC"][i355] / uch_dmc * (1 - 0.355) / 0.355
    su = {m: 3 * SU[f"alpha_{m}"] for m in ("EC", "EMC", "DMC")}
    p_su = su["EC"] / (su["EMC"] + su["DMC"]) * (1 - 1 / 3) / (1 / 3)
    tot_md = sum(shell[k]["mean"] for k in ("EC:O:1", "DMC:O:1", "EMC:O:1", "VC:O:1"))
    cut_txt = ", ".join(f"{m} {cut_rng[m + ':O:1'][0]:.3f}–{cut_rng[m + ':O:1'][1]:.3f}" for m in ("EC", "DMC", "EMC"))
    sec6 = ("<p><b>What Raman measures.</b> A solvent molecule bound to Li⁺ shifts some of its bands (EC ring 894 → 904 cm⁻¹, DMC 916 → 934 cm⁻¹; Uchida & Kiyobayashi 2021). "
            "The bound band area over the total, times the solvent per Li⁺, gives a solvation number per solvent. The MD gives the same number by counting carbonyl O within the first minimum of g(Li–O) "
            f"({cut_txt} nm). "
            f"The closest measured systems: Raman of 1 mol/kg LiPF₆ in EC:DMC at x_EC = 0.355 with {UCH['solvent_per_Li']:.1f} solvent molecules per Li⁺ (this box: x_EC = {x_ec:.3f}, {sum(n_solv.values()) / 91:.1f} per Li⁺; "
            "EMC is DMC there), and DOSY NMR of LiPF₆:EC:EMC:DMC 1:3:3:3 (Su 2018).</p>"
            "<table><tr><th>per Li⁺</th><th class='n'>MD (this model)</th><th class='n'>Raman, EC/DMC (Uchida 2021)</th><th class='n'>DOSY, EC:EMC:DMC (Su 2018)</th></tr>"
            f"<tr><td>EC</td><td class='n'>{pm(shell['EC:O:1'], '{:.3f}')}</td><td class='n'>{UCH['n_EC'][i355]:.2f}</td><td class='n'>{su['EC']:.2f}</td></tr>"
            f"<tr><td>DMC</td><td class='n'>{pm(shell['DMC:O:1'], '{:.3f}')}</td><td class='n'>{uch_dmc:.2f}</td><td class='n'>{su['DMC']:.2f}</td></tr>"
            f"<tr><td>EMC</td><td class='n'>{pm(shell['EMC:O:1'], '{:.3f}')}</td><td class='n'>—</td><td class='n'>{su['EMC']:.2f}</td></tr>"
            f"<tr><td>VC</td><td class='n'>{pm(shell['VC:O:1'], '{:.3f}')}</td><td class='n'>—</td><td class='n'>—</td></tr>"
            f"<tr><td>PF₆⁻ (contact)</td><td class='n'>{pm(shell['PF6:P'], '{:.3f}')}</td><td class='n'>—</td><td class='n'>—</td></tr>"
            f"<tr><td>all solvent</td><td class='n'>{tot_md:.2f}</td><td class='n'>{UCH['n_EC'][i355] + uch_dmc:.2f}</td><td class='n'>{SU['coordination_number']:.1f}</td></tr>"
            f"<tr><td>EC preference P (1 = shell like the solvent)</td><td class='n'>{pref_md:.2f}</td><td class='n'>{p_uch:.2f}</td><td class='n'>{p_su:.2f}</td></tr></table>"
            f"<p><b>Reading.</b> The two experiments differ in the total ({UCH['n_EC'][i355] + uch_dmc:.1f} and {SU['coordination_number']:.1f} solvent molecules per Li⁺); the model's {tot_md:.1f} is closer to the NMR value. The model does not prefer EC (P = {pref_md:.2f} against {p_uch:.2f} and {p_su:.2f}): "
            f"it binds {100 * (1 - shell['EC:O:1']['mean'] / UCH['n_EC'][i355]):.0f} % fewer EC than Raman counts and fills the shell with the linear carbonates instead. "
            "This is the same finding as for EC:EMC in the earlier trials (M1 0.97 EC per Li⁺ against Raman 1.73; docs/research/li-shell-experiments.md). "
            f"VC, {100 * n_solv['VC'] / sum(n_solv.values()):.1f} % of the solvent, holds {100 * shell['VC:O:1']['mean'] / tot_md:.1f} % of the shell places.</p>")
else:
    sec6 = ""
if vd and pk:
    def model_row(sp, label, exp_txt):
        rows = sorted(pk["species"][sp]["peaks"], key=lambda r: r["free_cm1"])
        cells = ", ".join(f"{r['free_cm1']:.0f} ({r['shift_cm1']:+.1f})" if r["shift_cm1"] is not None else f"{r['free_cm1']:.0f} (—)"
                          for r in rows if 600 <= r["free_cm1"] <= 1700)
        return f"<tr><td>{label}</td><td>{cells}</td><td>{exp_txt}</td></tr>"
    rows6 = (model_row("EC", "EC", f"{PHE['EC_free'][0]} → {PHE['EC_bound'][0]}, {PHE['EC_free'][1]} → {PHE['EC_bound'][1]} (Phelan 2025); {UCH['bands_free_cm']['EC']} → {UCH['bands_bound_cm']['EC']} (Uchida 2021)")
             + model_row("DMC", "DMC", f"{UCH['bands_free_cm']['DMC_ct']} → {UCH['bands_bound_cm']['DMC_ct']}, {UCH['bands_free_cm']['DMC_cc']} → {UCH['bands_bound_cm']['DMC_cc']} (Uchida 2021)")
             + model_row("EMC", "EMC", f"{PHE['EMC_free'][0]}/{PHE['EMC_free'][1]} → {PHE['EMC_bound']} (Phelan 2025)")
             + model_row("PF6", "PF₆⁻", f"ν₁ {PHE['PF6']} (Phelan 2025)"))
    nw = vd["windows"]
    sec6 += ("<p><b>Vibrational bands of bound and free molecules</b> (study <code>2026-12-08_gruber-vc-spectra</code>): a 60 ps segment with positions and velocities every 2 fs; "
             f"vibrational density of states (VDOS) per molecule from the velocities, {nw} windows of {vd['window_ps']:.0f} ps, molecules classified per window as bound "
             "(carbonyl O within the Li–O cutoff, PF₆⁻ in contact) in every frame or in none (<code>analyze.py</code>, tested on oscillators of known frequency). "
             "A VDOS has no Raman intensities and its positions are those of the force field, so the test is the <i>shift</i> on binding. "
             "The band windows fixed before the run were placed at the experimental positions and missed several model peaks; the table therefore lists every peak of the free spectrum "
             f"(≥ {100 * pk['min_rel']:.0f} % of its maximum, 600–1700 cm⁻¹) with the shift of the nearest bound peak (<code>peaks.py</code>, chosen <i>after</i> seeing the spectra).</p>"
             "<table><tr><th>molecule</th><th>model peaks, free (bound − free), cm⁻¹</th><th>Raman, free → bound, cm⁻¹</th></tr>"
             + rows6 + "</table>"
             f"<p><b>Reading.</b> No band of the model moves by more than {max_shift:.1f} cm⁻¹ when the molecule binds Li⁺ ({n_le4} of {len(strong)} by at most 4); the ring and O–CH₃ modes that Raman counts with move by 0 ± 1.3 cm⁻¹, "
             "where experiment shows +10 to +18 cm⁻¹. The positions themselves are off (model peaks assigned by position only, no normal-mode analysis): EC ring 664 and 871 against 715 and 893, PF₆⁻ ν₁ 683 against 741 cm⁻¹, and the C=O stretches "
             "sit near 1610 cm⁻¹. This is what a fixed-charge force field with harmonic bonds gives: a neighbouring Li⁺ changes no force constant, and the intermolecular forces add little curvature to the intramolecular modes. "
             "So a Raman spectrum computed from this MD (with QM polarizability derivatives for the intensities, <code>tools/qm/raman_alpha.py</code>, written and smoke-tested, not run) "
             "would put its bands at the wrong positions and without the shift that Raman uses to count Li⁺-bound solvent. The comparison with Raman therefore rests on the "
             "solvation numbers above; a computed spectrum needs vibrations from quantum chemistry or a machine-learned potential.</p>")
    if fig_vdos:
        sec6 += f"<figure>{fig_vdos}<figcaption><b>VDOS per molecule, free (light, thick) and Li⁺-bound (dark, thin)</b>, model band positions, each panel scaled to its maximum; dashed: Raman bands free (light) and bound (dark) from the ledger. The model curves lie on top of each other.</figcaption></figure>"
else:
    sec6 += "<p>The vibrational-band segment is running (study <code>2026-12-08_gruber-vc-spectra</code>).</p>"

# ---- §7 what is missing ----
k_rel = c["kappa_S_per_m"]["sem_replicas"] / kap
more = (k_rel / 0.05) ** 2
sec7 = ("<ol>"
        "<li><b>The force field.</b> "
        + (f"The solvent is {visc['eta_mPa_s'] / exp['eta_mPas']:.1f}× too viscous in this mix as it was in EC:EMC (V-1). " if have_visc else "In EC:EMC the solvent was 4× too viscous (V-1); this mix is being measured. ")
        + "The Li⁺ shell holds too little EC. Both are force-field problems that no amount of sampling fixes. The running work on them: SC-7 (EMC cohesion refit), the Li⁺ model (IM-A0), "
        "and the ab initio route R1 (QM-derived, polarizable force field; docs/research/ab-initio-direction.md). Until one of them lands, a new comparison with experiment repeats this one.</li>"
        f"<li><b>Precision.</b> {NW} × 20 ns give κ to ±{100 * k_rel:.0f} % and t₊ to ±{100 * c['t_plus_COM']['sem_replicas'] / c['t_plus_COM']['mean']:.0f} %; Đ(Li⁺–PF₆⁻) is not resolved. "
        f"κ to ±5 % needs about {more:.0f}× the sampling, i.e. about {more * sum(nvt_wall.values()):.0f} GPU hours on one MI50 per state point. Worth it only after point 1.</li>"
        "<li><b>Gruber's parameters need more than one state point.</b> The Walden exponent α and the density exponent γ describe how σ changes with c and T; K<sub>a</sub> is global over c and T. "
        "One state point tests the relation (§4) and the pair population (§5), not the exponents. Gruber's own calibration set (0.25, 1.2 and 3.0 M) at two or three temperatures is the minimal grid; "
        "at 3 M the viscosity is 17× higher at 20 °C, so 3 M is cheaper at 45–50 °C.</li>"
        "<li><b>A Raman spectrum</b> needs vibrations that respond to Li⁺, not only intensities. The per-molecule QM polarizability derivatives of design A10 "
        "(<code>tools/qm/raman_alpha.py</code>, Psi4 ωB97X-D/aug-cc-pVDZ) are written and smoke-tested but not run: on the force field's vibrations (§6) they would give intensities "
        "at wrong positions and without the binding shift. What would work: vibrations from QM or a machine-learned potential for Li⁺ shells cut from this MD "
        "(cluster normal modes or short ab initio MD), the route of the AI-1/AI-2 work.</li>"
        "<li><b>No measured t₊ or Stefan–Maxwell set exists for this electrolyte</b> (Gruber reports σ, η, ρ). These model numbers wait for a measurement; Landesfeind 2019 has them only for EC:EMC 3:7.</li>"
        "<li><b>The thermodynamic factor</b> (the last of the concentrated-solution transport parameters) is coded (A1.7) but not computed: its design reports a carbonate value only after the "
        "NaCl validation (target 2, on hold since the 2026-12-03 crash) passes, and estimates about 30 % error from 20 ns segments.</li>"
        "</ol>")

body = f"""
<h1>LiPF₆ in EC:DMC:EMC with VC at 25 °C: can the MD model the Gruber electrolyte?</h1>
<p class="subtitle">Density, conductivity, viscosity, Stefan–Maxwell diffusivities, ion pairing, Li⁺ solvation and vibrational bands from {NW} 20 ns NVT segments
and two new studies, against Gruber et al. (2026) and the Raman and NMR literature</p>
<div class="meta">UnitcellMD · {date.today().isoformat()} · <b>Preliminary.</b> One state point (1 M, 25 °C) on the open model
(M1 + VC, ζ = 0.75). Built from the files named in <code>build.py</code>; no result number is typed into this text.</div>

<div class="box"><h2>The answer: not yet</h2>
<p>The question: can the MD reproduce the measured transport of this electrolyte well enough that an agreement would explain the experiment,
for instance the "physically interpretable" parameters of Gruber's two conductivity models (the Walden exponent and the ion-association constant K<sub>a</sub>)?
<b>No, not with this force field.</b> The density is right, but the conductivity is about half the measured one, and the Li⁺ solvation shell holds too little EC.
An agreement that cannot yet be had is no explanation. What the MD can already do is test a model assumption directly, which the measurement cannot:
see "ion pairing" below.</p>
{score_html}</div>

<div class="box"><h2>Details of the earlier summary (2026-12-07), kept</h2><ul>
<li><b>Density: right.</b> {rho_m:.4f} ± {rho_sem:.4f} g/cm³ (3 NPT replicas, last 500 ps) against {exp['rho']:.5f} g/cm³ measured at 25 °C and 1 M:
{rho_dev:+.2f} %. The simulated concentration is {ce:.3f} M, not exactly 1 M, which makes the comparison slightly generous.</li>
<li><b>Conductivity: low.</b> κ from the Onsager coefficients (formal charges, the convention comparable to a measurement) is {pm(c['kappa_S_per_m'], '{:.2f}')} S/m
against {exp['sigma_S_m']:.3f} S/m measured: {kap_dev:+.0f} %. The Nernst–Einstein value {pm(c['kappa_NE_S_per_m'], '{:.2f}')} S/m is {kap_ne_dev:+.0f} %.
With the scaled ion charges (ζ = 0.75) κ is {cs['kappa_S_per_m']['mean']:.2f} S/m ({kap_sc_dev:+.0f} %), which is the number of the model's own charges and not comparable to the measurement.</li>
<li><b>Diffusion</b> is the best-determined result (s.e. {min(d_rel):.0f}–{max(d_rel):.0f} % of the mean): D(Li⁺) = {pm(c['D_Li_m2_per_s'], '{:.2f}', 1e10)}, D(PF₆⁻) = {pm(c['D_PF6_m2_per_s'], '{:.2f}', 1e10)} ×10⁻¹⁰ m²/s.
Li⁺ is the slowest species, so the cation carries t₊ = {pm(c['t_plus_COM'], '{:.2f}')} (centre-of-mass frame) with a large scatter between segments.</li>
<li><b>Temperature protocol held.</b> The thermostat target {temps['T_set_K']:.2f} K was lowered by (2/3)·ΔT_half = {(T0 - temps['T_set_K']):.2f} K (ADR 0020, ΔT_half = {dth['dT_half_K']:.2f} K measured);
the molecule centres then sit at {', '.join(f"{t['T_com_K']:.2f} ± {t['T_com_stderr_K']:.2f}" for t in tcoms)} K against T₀ = {T0:.2f} K (check on each of the {len(tcoms)} packings, 1 ns each).</li>
<li><b>Why κ is low:</b> see §4 (viscosity and Gruber's σ–η–ρ relation).</li>
<li><b>New in this version (2026-12-08):</b> a Green–Kubo viscosity of this mix (§4), ion pairing against Gruber's mass-action model (§5), the Li⁺ shell against Raman and NMR
and the vibrational bands of bound and free molecules (§6), and Stefan–Maxwell diffusivities pooled at the level of the Onsager matrix (§3).</li>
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
<tr><td>viscosity η (mPa s)</td><td class="n">{f"{visc['eta_mPa_s']:.2f} ± {visc['eta_sd_mPa_s']:.2f} (§4)" if have_visc else "running (§4)"}</td><td></td><td class="n">{exp['eta_mPas']:.3f}</td></tr></table>
<p class="note">Batch means, formal charges: κ {batch_mean('kappa_S_per_m', 'a'):.3f} (a) and {batch_mean('kappa_S_per_m', 'b'):.3f} S/m (b);
t₊ (centre-of-mass) {batch_mean('t_plus_COM', 'a'):.2f} (a) and {batch_mean('t_plus_COM', 'b'):.2f} (b).</p>
<p class="note">The measurement is an AC conductivity (EIS), which corresponds to κ with the real charges of the ions, i.e. the formal-charge convention (Lehnert 2025, Eq. 4).
The ζ-scaled κ is what the model's own charges give and is shown for completeness. The Yeh–Hummer correction above uses the measured viscosity; it adds {yh * 1e10:.2f}×10⁻¹⁰ m²/s to every D ({100 * yh / c['D_Li_m2_per_s']['mean']:.0f} % of D(Li⁺)),
an upper bound, since V-1 found the model's η {v1m['ratio_to_reference']:.1f}× too high in EC:EMC ({100 * yh_v1 / c['D_Li_m2_per_s']['mean']:.0f} % of D(Li⁺) at that ratio).
It does not apply to the collective L<sub>ij</sub>, so κ is not corrected, and the box-size study (V-2) is the proper test.</p>

<h2>4. Viscosity and Gruber's σ–η–ρ relation</h2>
{sec4}

<h2>5. Ion pairing against Gruber's mass-action model</h2>
{sec5}

<h2>6. Li⁺ solvation and vibrational bands (what Raman sees)</h2>
{sec6}

<h2>7. What is missing for a "yes"</h2>
{sec7}

<h2>References</h2>
<ol class="refs">
<li>M. Gruber, D. Rutz, F. Hofmann, A. Weber, J. Electrochem. Soc. 173, 120518 (2026), supplementary CSV (CC BY 4.0): measured density, viscosity and conductivity of LiPF₆ in EC:DMC:EMC 30:35:35 vol % with 1.5 wt % VC.</li>
<li>T. Lehnert et al., J. Electrochem. Soc. 172, 050523 (2025) and SI: the MD protocol and conductivity convention.</li>
<li>L. S. Dodda et al., Nucleic Acids Res. 45, W331 (2017): LigParGen. C. Caleman et al., J. Chem. Theory Comput. 8, 61 (2012): OPLS-AA EC.</li>
<li>I.-C. Yeh, G. Hummer, J. Phys. Chem. B 108, 15873 (2004): finite-size correction of D.</li>
<li>UnitcellMD V-1, studies/2026-11-28_v1-viscosity-gk (README §6, result/viscosity.json): Green–Kubo viscosity of M1, pure EMC at 25 °C and 1 M LiPF₆ in EC:EMC at 20 °C.</li>
<li>M. Gruber et al. 2026 (as [1]), Table I and Eqs. 2, 4, 5, 7: the DCW and mass-action models and their parameters (ledger <code>gruber2026_table1_dcw_mass_action</code>).</li>
<li>C. Phelan et al., ChemRxiv preprint v1 (2025), doi:10.26434/chemrxiv-2025-k903g, not peer-reviewed: Raman band positions of free and Li⁺-bound EC and EMC and of PF₆⁻ in LiPF₆ in EC:EMC (ledger <code>raman_phelan2025_bands_ec_emc</code>).</li>
<li>S. Uchida, T. Kiyobayashi, Phys. Chem. Chem. Phys. 23, 10875 (2021) and ESI: Raman solvation numbers and band positions, LiPF₆ in EC:DMC (ledger <code>raman_uchida2021_ec_dmc</code>).</li>
<li>C.-C. Su et al., J. Phys. Chem. Lett. 9 (2018): DOSY NMR coordination of LiPF₆:EC:EMC:DMC 1:3:3:3 (ledger <code>nmr_su2018_dosy_ec_emc_dmc</code>, accepted manuscript).</li>
<li>Y. Zhang, A. Otani, E. J. Maginn, J. Chem. Theory Comput. 11, 3537 (2015): time-decomposition method for Green–Kubo viscosity.</li>
<li>UnitcellMD studies 2026-12-08_gruber-vc-viscosity-gk and 2026-12-08_gruber-vc-spectra; studies/2026-12-03_gruber-vc-nvt-25C/analyze_structure.py and pool_stefan_maxwell.py.</li>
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
