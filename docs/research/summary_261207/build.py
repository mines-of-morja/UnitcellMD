"""Build the results summary of 2026-12-07 (out1/summary.pdf in this folder): task V-6.

    UCMD_LOCAL_ROOT=<main checkout> HDF5_USE_FILE_LOCKING=FALSE ucmd-analysis/.venv/bin/python \
        docs/research/summary_261207/build.py

Dated successor of docs/research/summary_261126, which stays unchanged, with every point of Jo's feedback
(sections 1-5) answered. The first part is the 26 November build, unchanged: same sources, same numbers. The
"successor" part then renders the 26 November template (pinned) from them, checks that every quoted old text
occurs in it verbatim, and adds V-1 (viscosity.json), V-2 (finite-size/v2.json), V-3 (result.json), V-4
(density-c-T/v4.json), the corrections check (summary_261126-corrections/check.json), the measured points of
the SI's Fig. S1 (landesfeind-density/fig_s1_points.json) and quoted.json (checked verbatim at its commits).
No number is typed into the text. Run output (study indexes, the pilot's transport file) and ucmd-analysis are
read from UCMD_LOCAL_ROOT, default this checkout. Held under decision 12 of publication.md: built, not sent.
"""

from __future__ import annotations

import html as html_lib
import io
import json
import math
import os
import re
import shutil
import statistics as st
import subprocess
import sys
from datetime import date
from pathlib import Path
from string import Template

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from ucmd_analysis import constants as C

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
R = ROOT / "docs/research"
# run output stays local (studies/*/runs, index.json) and ucmd-analysis is its own repo: read them from the
# main checkout when this file sits in a worktree
LOCAL = Path(os.environ.get("UCMD_LOCAL_ROOT", ROOT))
OUT = HERE / "out1"
SC1_REF = "9eda5bd"  # SC-1 result commit (sc1.json and README "Result")
A17_REF = "1045065"  # ucmd-analysis: A1.7 target 1, result.json and REPORT.md
# validated categorical palette (dataviz validator, light surface): M0, M1, water
BLUE, ORANGE, AQUA = "#2a78d6", "#eb6834", "#1baf7a"
INK, MUTED, GRID, BAND = "#1f1f1e", "#6b6a63", "#e4e3de", "#efeee9"
LIT = json.loads((R / "summary/literature.json").read_text())["entries"]
v: dict[str, str] = {}


def git_show(ref: str, path: str) -> str:
    cmd = ["git", "-C", str(ROOT), "show", f"{ref}:{path}"]
    return subprocess.run(cmd, capture_output=True, text=True, check=True).stdout


def f(x: float, nd: int = 2) -> str:
    return f"{x:.{nd}f}".replace("-", "−")


def sf(x: float, nd: int = 1) -> str:
    return ("+" if x > 0 else "") + f(x, nd)


def mean_se(xs: list[float]) -> tuple[float, float]:
    return st.fmean(xs), st.stdev(xs) / math.sqrt(len(xs))


def pm(m: float, s: float, nd: int = 2) -> str:
    return f"{f(m, nd)} ± {f(s, nd)}"


def plain_text(html: str) -> str:
    """Text of an HTML fragment: block tags become spaces, inline tags vanish, whitespace collapses."""
    html = re.sub(r"</?(td|th|tr|li|p|div|h\d|ul|ol|table|figcaption|figure|br)\b[^>]*>", " ", html)
    return re.sub(r"\s+", " ", html_lib.unescape(re.sub(r"<[^>]+>", "", html))).strip()


# quotes, checked verbatim at their commit
Q = json.loads((HERE / "quoted.json").read_text())
for key, q in Q["quotes"].items():
    text = git_show(q.get("ref", Q["ref"]), q["path"])
    if q["context"] not in text or q["value"] not in q["context"]:
        sys.exit(f"quoted.json {key}: not verbatim in {q['path']}")
    v["q_" + key] = q["value"]

# ---------------------------------------------------------------- densities
rep = json.loads((R / "report/data.json").read_text())
sd = rep["solvent_densities"]
dens_rows: list[tuple[str, str, float, float, str, str]] = []  # label, model, dev %, se %, ref, note
table = ""
for s in ("EC", "PC", "DMC", "EMC", "MP"):
    cells = []
    for T in ("25", "40"):
        key = f"rho_{s.lower()}_{T}"
        sim = sd[f"{s.lower()}_{T}_on"]
        if key not in Q["quotes"]:
            cells.append(f"<td class='n'>{f(sim['rho'], 4)}</td><td class='n note'>"
                         f"{'supercooled' if s == 'EC' else 'not measured'}</td>")  # fmt: skip
            continue
        meas = float(Q["quotes"][key]["value"])
        dev = 100 * (sim["rho"] / meas - 1)
        # the README's rounded deviation must agree with the one computed here
        stated = next(p for p in Q["quotes"][key]["context"].split("|") if Q["quotes"][key]["value"] in p)
        if f"{abs(dev):.1f} %" not in stated:
            sys.exit(f"{key}: computed {dev:.2f} % does not match the README cell {stated!r}")
        bold = abs(dev) > 2
        cells.append(f"<td class='n'>{f(sim['rho'], 4)}</td><td class='n'>"
                     f"{'<b>' if bold else ''}{sf(dev)} %{'</b>' if bold else ''}</td>")  # fmt: skip
        dens_rows.append((f"{s}, {T} °C", "M0", dev, 100 * sim["rho_sem"] / meas, "measured", ""))
    table += f"<tr><td>{s}</td>{''.join(cells)}</tr>"
v["solvent_rows"] = table

ec_idx = json.loads((LOCAL / "studies/2026-11-20_ec-opls-test/index.json").read_text())["runs"]
ec_m1 = next(r for r in ec_idx if r["system"] == "ec_oplsaa_1000")["density_g_cm3"]
ec_m0 = next(r for r in ec_idx if r["system"] == "ec_ligpargen_1000")["density_g_cm3"]
cal = LIT["caleman2012_ec_oplsaa"]["value"]
v["ec_m1"], v["ec_m0_39"], v["ec_exp39"] = f(ec_m1, 4), f(ec_m0, 4), f(cal["rho_exp"] / 1000, 4)
v["ec_m1_dev"] = sf(100 * (ec_m1 / (cal["rho_exp"] / 1000) - 1))
v["ec_m0_dev39"] = sf(100 * (ec_m0 / (cal["rho_exp"] / 1000) - 1))
dens_rows.append(("EC, 39 °C (M1)", "M1", 100 * (ec_m1 / (cal["rho_exp"] / 1000) - 1), 0.0, "measured", ""))

lf = LIT["landesfeind2019_density_fit_ec_emc_3_7"]["value"]
rho_lf = lf["p1"] + lf["p2"] * 1.0 + lf["p3"] * 293.15
v["rho_lf"] = f(rho_lf, 3)
t2 = json.loads((R / "trials/T2/t2_result.json").read_text())
scan = json.loads((R / "summary_261125/data/scan.json").read_text())
sc1 = json.loads(git_show(SC1_REF, "docs/research/timestep/sc1.json"))
el: list[tuple[str, str, float, float, int, str]] = []
gpu = rep["electrolyte_npt"]["gpu"]["rho"]
el.append(("M0, first NPT run (GPU, 3 ns)", "M0", gpu[0], gpu[1], 1, "1 fs"))
for m in ("M0", "M1"):
    xs = [r["density"]["density_g_cm3"]["mean"] for r in t2["runs"].values() if r["model"] == m]
    el.append((f"{m}, trial T2 (5 ns)", m, *mean_se(xs), len(xs), "1 fs"))
xs = [r["density"] for r in scan["runs"].values() if r["knob"] == "base"]
el.append(("M1, scan baselines (5 ns)", "M1", *mean_se(xs), len(xs), "1 fs"))
xs = [r["rho"] for r in sc1["density"]["1M"]["runs"]["0.5"]]
el.append(("M1, SC-1 (5 ns)", "M1", *mean_se(xs), len(xs), "0.5 fs"))
rows = ""
for label, m, rho, se, n, dt in el:
    dev = 100 * (rho / rho_lf - 1)
    rows += (f"<tr><td>{label}</td><td class='n'>{dt}</td><td class='n'>{n}</td>"
             f"<td class='n'>{pm(rho, se, 4)}</td><td class='n'>{sf(dev, 2)} %</td></tr>")  # fmt: skip
    dens_rows.append((f"1 M: {label.split(' (')[0]}", m, dev, 100 * se / rho_lf, "fit", dt))
v["el_rows"] = rows
v["n_el"] = {4: "four", 5: "five", 6: "six"}.get(len(el), str(len(el)))
m1_t2 = next(r for r in el if r[0].startswith("M1, trial T2"))
v["m1_el_dev"] = sf(100 * (m1_t2[2] / rho_lf - 1), 1)
m0_devs = {r[0]: r[2] for r in dens_rows if r[1] == "M0"}
v["m0_max_dense"] = f(max(m0_devs.values()), 1)
v["m0_ec_light"] = f(-m0_devs["EC, 40 °C"], 1)
v["el_lo"] = sf(min(100 * (r[2] / rho_lf - 1) for r in el), 1)
v["el_hi"] = sf(max(100 * (r[2] / rho_lf - 1) for r in el), 1)

for key, label in (("1M", "1 M box"), ("EMC", "pure EMC"), ("water", "water")):
    d = sc1["density"][key]
    v[f"sc1_{key}"] = f"{sf(d['diff_pct'], 2)} ± {f(d['se_pct'], 2)} %"

wr = json.loads((R / "results/wu2006-spcfw-water/data/results.json").read_text())
wl = json.loads((R / "results/wu2006-spcfw-water/literature.json").read_text())["entries"]
wt = wl["wu2006_spcfw_table2"]["value"]
rho_w = wr["density_g_cm3"]
v["w_rho"], v["w_rho_wu"] = pm(rho_w["mean"], rho_w["sem"], 4), f(wt["rho_g_cm3"]["value"], 3)
v["w_rho_dev"] = sf(100 * (rho_w["mean"] / wt["rho_g_cm3"]["value"] - 1), 2)
dens_rows.append(("SPC/Fw water, 25 °C", "W", 100 * (rho_w["mean"] / wt["rho_g_cm3"]["value"] - 1),
                  100 * rho_w["sem"] / wt["rho_g_cm3"]["value"], "Wu 2006 (model)", "1 fs"))  # fmt: skip

# ---------------------------------------------------------------- transport
p = LIT["landesfeind2019_kappa_eq15_ec_emc"]["value"]
e = math.exp(1000.0 / 293.15)
k_exp = p["p1"] * (1 + 293.15 - p["p2"]) * (1 + p["p3"] + p["p4"] * (1 + p["p5"] * e)) / (1 + p["p6"] * e) / 10
v["k_exp"], v["k_lo"], v["k_hi"] = f(k_exp), f(0.85 * k_exp), f(1.15 * k_exp)
tr = json.loads((LOCAL / "studies/2026-11-19_transport-pilot/runs/ec-emc_3-7w_1.0M/T20C/transport.repaired.json").read_text())
kap: list[tuple[str, str, str, float, float, int]] = []  # label, model, kind, value, se, runs
kap.append(("pilot, 20 ns NVT", "M0", "κ", tr["kappa_S_per_m"]["mean"], tr["kappa_S_per_m"]["sem"], 1))
kap.append(("pilot, 20 ns NVT", "M0", "κ_NE", tr["kappa_NE_S_per_m"]["mean"], tr["kappa_NE_S_per_m"]["sem"], 1))
for m in ("M0", "M1"):
    xs = [r["reported_only"]["kappa_NE_S_per_m"]["mean"] for r in t2["runs"].values() if r["model"] == m]
    kap.append(("trial T2, 3 × 5 ns NPT", m, "κ_NE", *mean_se(xs), len(xs)))
xs = [r["kappa_NE"] for r in scan["runs"].values() if r["knob"] == "base"]
kap.append(("scan baselines, 3 × 5 ns NPT", "M1", "κ_NE", *mean_se(xs), len(xs)))
best = max((r for r in scan["runs"].values() if r["knob"] != "base"), key=lambda r: r["kappa_NE"])
best_name = next(k for k, r in scan["runs"].items() if r is best)
noise = scan["noise_sd_ln"]["kappa_NE"]
kap.append((f"largest scan probe ({best_name.replace('_', ' ')})", "M1", "κ_NE", best["kappa_NE"],
            best["kappa_NE"] * noise, 1))  # fmt: skip
rows = ""
for label, m, kind, val, se, n in kap:
    kind_html = "κ<sub>NE</sub>" if kind == "κ_NE" else "κ"
    rows += (f"<tr><td>{label}</td><td>{m}</td><td>{kind_html}</td><td class='n'>{n}</td>"
             f"<td class='n'>{pm(val, se)}</td><td class='n'>{f(val / k_exp, 2)}</td></tr>")  # fmt: skip
v["k_rows"] = rows
v["k_ratio_m1"] = f(k_exp / kap[3][3], 1)
v["k_ratio_pilot"] = f(k_exp / kap[0][3], 1)
v["k_ratio_lo"] = f(min(k_exp / r[3] for r in kap[:-1]), 1)  # model runs, not the probe
v["noise_k"] = f"{100 * noise:.0f}"
v["best_k"], v["best_name"] = f(best["kappa_NE"]), best_name.replace("_", " ")
v["best_frac"] = f"{100 * best['kappa_NE'] / k_exp:.0f}"
v["best_rho_dev"] = sf(100 * (best["density"] / rho_lf - 1), 1)
v["best_in_band"] = "inside" if abs(best["kappa_NE"] / k_exp - 1) <= 0.15 else "outside"

t1 = json.loads((R / "trials/T1/t1_result.json").read_text())["stats"]
tl = LIT["landesfeind2019_tplus_1M_20C_ec_emc"]["value"]
lv = LIT["lehnert2025_tplus_vol_ec_emc"]["value"]
lcs = LIT["lehnert2025_tplus_com_sol_fit_ec_emc"]["value"]
v["tp_sol"], v["tp_com"] = pm(t1["SOL"]["mean"], t1["SOL"]["sem"]), pm(t1["COM"]["mean"], t1["COM"]["sem"])
v["tp_vol"] = f"{pm(t1['VOL_A']['mean'], t1['VOL_A']['sem'])} / {f(t1['VOL_B']['mean'])}"
v["tp_lf"], v["tp_lf_fit"] = f(tl["measured"]), f(tl["fit"])
v["tp_l_vol_md"], v["tp_l_vol_nmr"] = f(lv["md"], 3), f(lv["enmr"], 3)
v["tp_l_sol"] = f(lcs["SOL"]["t0"] + lcs["SOL"]["t1"] * 1.0, 3)
v["tp_l_com"] = f(lcs["COM"]["t0"] + lcs["COM"]["t1"] * 1.0, 3)
v["tp_sol_z"] = f((t1["SOL"]["mean"] - tl["measured"]) / t1["SOL"]["sem"], 1)

drows = ""
D = [("pilot (M0, 1 run)", {k: tr[f"D_{k}_m2_per_s"]["mean"] for k in ("Li", "PF6", "EC", "EMC")})]
for m in ("M0", "M1"):
    runs = [r["reported_only"] for r in t2["runs"].values() if r["model"] == m]
    D.append((f"T2 {m} (3 runs)", {k: st.fmean(r[f"D_{k}_m2_per_s"]["mean"] for r in runs) for k in ("Li", "PF6", "EC", "EMC")}))
base = [r for r in scan["runs"].values() if r["knob"] == "base"]
D.append(("scan M1 (3 runs)", {k: st.fmean(r[f"D_{k}"] for r in base) for k in ("Li", "PF6", "EC", "EMC")}))
for label, dd in D:
    drows += f"<tr><td>{label}</td>" + "".join(f"<td class='n'>{f(dd[k] * 1e11, 1)}</td>" for k in ("Li", "PF6", "EC", "EMC")) + "</tr>"
v["d_rows"] = drows
sd1 = sc1["D"]["1M"]
v["sc1_d_lo"] = f(min(100 * (math.exp(sd1[k]["diff"]) - 1) for k in sd1), 0)
v["sc1_d_hi"] = f(max(100 * (math.exp(sd1[k]["diff"]) - 1) for k in sd1), 0)

dw = wr["D_pbc_1e-5_cm2_s"]
fs = wr["D_finite_size_1e-5_cm2_s"]
eta = wr["viscosity_mPa_s"]
v["w_d"], v["w_d_wu"] = pm(dw["mean"], dw["sem"]), f(wt["Ds_1e-5_cm2_s"]["value"])
v["w_d_exp_box"] = f(fs["D_expected_in_wu_box"])
v["w_eta"], v["w_eta_wu"] = pm(eta["mean"], eta["sem"], 3), f(wt["eta_cP_at_300.2_K"]["value"])
v["w_eta_inacc"] = f(wt["eta_cP_at_300.2_K"]["inaccuracy"])

# A1.7 target 1 (ucmd-analysis, pinned commit)
a17 = json.loads(subprocess.run(["git", "-C", str(LOCAL / "ucmd-analysis"), "show", f"{A17_REF}:validation/a17-lj/result.json"],
                                capture_output=True, text=True, check=True).stdout)  # fmt: skip
c17 = a17["criterion"]
v["a17_verdict"], v["a17_value"], v["a17_diff"], v["a17_bound"] = c17["verdict"], pm(c17["value"], c17["se"], 4), sf(c17["difference"], 4), f(c17["bound"], 4)
v["a17_dmu"] = pm(*a17["npt"]["dmu_dlnx"]["matrix_0.2"], 3)
v["a17_nvt"] = f(a17["nvt_minus_npt_in_se"], 2)
v["a17_ref"] = A17_REF
src = subprocess.run(["git", "-C", str(LOCAL / "ucmd-analysis"), "show", f"{A17_REF}:validation/a17-lj/analyze.py"],
                     capture_output=True, text=True, check=True).stdout  # fmt: skip
line = next(x for x in src.splitlines() if x.startswith("TARGET, TARGET_ERR = "))
tgt, tgt_err = (float(x) for x in line.split("=")[1].split("#")[0].split(","))
v["a17_target"] = pm(tgt, tgt_err, 3)
v["a17_word"] = {"pass": "passed", "FAIL": "failed"}.get(c17["verdict"], c17["verdict"])

# ---------------------------------------------------------------- against the literature (section 6, added 27 November)
DCT = R / "density-c-T"
sc4 = json.loads((DCT / "sc4.json").read_text())
av = json.loads((DCT / "apparent_volume.json").read_text())
vz = json.loads((DCT / "v_phi_zeta.json").read_text())
s3 = json.loads((DCT / "slope3M.json").read_text())
v["sc4_slope"] = pm(sc4["drho_dc"]["value"], sc4["drho_dc"]["se"], 4)
v["lf_slope"] = f(lf["p2"], 4)
v["sc4_slope_def"] = f(100 * (1 - sc4["drho_dc"]["value"] / lf["p2"]), 0)
v["sc4_dT"], v["lf_dT"] = f(1e3 * sc4["drho_dT"]["value"], 3), f(1e3 * lf["p3"], 2)
pts = sc4["points"]
v["sc4_01"], v["sc4_3"] = sf(pts["0.1 M, 20 C"]["dev_pct"], 1), sf(pts["3 M, 20 C"]["dev_pct"], 1)
v["sc4_1"] = sf(pts["1 M, 20 C"]["dev_pct"], 1)
v["vphi_exp"] = f(av["experiment"]["v_phi_cm3_mol"], 1)
v["vphi_1"] = f(av["model"]["points"]["1 M, 20 C"]["v_phi_cm3_mol"], 1)
v["vphi_3"] = f(av["model"]["points"]["3 M, 20 C"]["v_phi_cm3_mol"], 1)
v["rho0_off"] = sf(av["model"]["rho0_vs_experiment_pct"], 1)
dvz = {k: vz[k]["dv_phi_dzeta_cm3_mol"] for k in ("1M", "3M")}
v["dvz_1"], v["dvz_3"] = f(dvz["1M"], 0), f(dvz["3M"], 0)
zstar = {k: 0.75 + (vz["experiment_v_phi_cm3_mol"] - vz[k]["runs"]["0.75"]["v_phi_cm3_mol"]) / dvz[k] for k in dvz}
v["zstar_1"], v["zstar_3"] = f(zstar["1M"], 2), f(zstar["3M"], 2)
v["s3_ratio"] = f(s3["ratio_zeta"], 2)

# Lehnert's boxes: the density their particle numbers imply at the target c (our arithmetic)
aw = LIT["iupac_atomic_weights"]["value"]
M_ = {"EC": 3 * aw["C"] + 4 * aw["H"] + 3 * aw["O"], "EMC": 4 * aw["C"] + 8 * aw["H"] + 3 * aw["O"],
      "Li": aw["Li"], "PF6": aw["P"] + 6 * aw["F"]}  # fmt: skip
t1s = LIT["lehnert2025_table_s1_ec_emc"]["value"]
leh: list[tuple[float, float, float]] = []  # c, rho implied, deviation from the fit of [1] in %
for i, c in enumerate(t1s["c_M"]):
    mass = sum(t1s[s][i] * M_[s] for s in M_)  # g per mol of boxes
    rho = mass * c / (1000 * t1s["Li"][i])  # g/cm3: box volume = N_pairs / (N_A c)
    leh.append((c, rho, 100 * (rho / (lf["p1"] + lf["p2"] * c + lf["p3"] * 293.15) - 1)))
cs, rs = [x[0] for x in leh], [x[1] for x in leh]
cm, rm = st.fmean(cs), st.fmean(rs)
leh_slope = sum((a - cm) * (b - rm) for a, b in zip(cs, rs)) / sum((a - cm) ** 2 for a in cs)
v["leh_slope"] = f(leh_slope, 4)
v["leh_3"] = sf(leh[-1][2], 1)
v["leh_1"] = sf(next(x for x in leh if x[0] == 1.0)[2], 1)
v["leh_pairs_1"] = str(t1s["Li"][t1s["c_M"].index(1.0)])
v["leh_pair_pct"] = f(100 / t1s["Li"][t1s["c_M"].index(1.0)], 0)

# Li+ shell against Lehnert's model and the DRS estimate
lsh = LIT["lehnert2025_shell_fig_s10"]["value"]
m1_runs = [r for r in t2["runs"].values() if r["model"] == "M1"]
w2 = {k: st.fmean(r["within_0.516nm"][f"{k}:O:1"] for r in m1_runs) for k in ("EC", "EMC")}
v["sh_l_ec"], v["sh_l_emc"] = f(lsh["EC"], 1), f(lsh["EMC"], 1)
v["sh_l_share"] = f"{100 * lsh['EC'] / (lsh['EC'] + lsh['EMC']):.0f}"
v["sh_ec"], v["sh_emc"] = f(w2["EC"], 2), f(w2["EMC"], 2)
v["sh_share"] = f"{100 * w2['EC'] / (w2['EC'] + w2['EMC']):.0f}"
m0_runs = [r for r in t2["runs"].values() if r["model"] == "M0"]
w0 = {k: st.fmean(r["within_0.516nm"][f"{k}:O:1"] for r in m0_runs) for k in ("EC", "EMC")}
v["sh_share_m0"] = f"{100 * w0['EC'] / (w0['EC'] + w0['EMC']):.0f}"
v["m0_emc"], v["m0_dmc"] = sf(m0_devs["EMC, 25 °C"]), sf(m0_devs["DMC, 25 °C"])
v["sh_first"] = f(st.fmean(r["first_shell_0.28nm"]["EC:O:1"] for r in m1_runs), 2)
v["drs"] = pm(*t2["drs_bound"], 1)

sea = LIT["saxe2025_seamm_table3"]["value"]
v["sea_emc"] = sf(100 * (sea["EMC"][1] / sea["EMC"][0] - 1), 0)
v["sea_dmc"] = sf(100 * (sea["DMC"][1] / sea["DMC"][0] - 1), 0)

# runs behind the numbers (study indexes, local)
STUDIES = [
    ("2026-11-17_solvent-densities-tail-on", "pure solvents, 25 and 40 °C"),
    ("2026-11-20_ec-opls-test", "pure EC, 39 °C, M0 and M1"),
    ("2026-11-17_electrolyte-npt-gpu", "1 M, first NPT run"),
    ("2026-11-19_transport-pilot", "1 M, transport pilot (NVT)"),
    ("2026-11-21_trial-t2-ec-model-1M", "1 M, trial T2, M0 and M1"),
    ("2026-11-24_parameter-sensitivity-1M", "1 M, sensitivity scan"),
    ("2026-11-25_timestep-1M-0p5fs", "1 M, SC-1 at 0.5 fs"),
    ("2026-11-25_timestep-emc-1fs", "pure EMC, SC-1 at 1 fs"),
    ("2026-11-25_timestep-emc-0p5fs", "pure EMC, SC-1 at 0.5 fs"),
    ("2026-11-20_water-spcfw-wu", "water, Wu protocol (NPT)"),
    ("2026-11-20_water-spcfw-viscosity-cpu", "water, Green–Kubo η (NVT, CPU)"),
    ("2026-11-25_water-npt-gpu", "water, 1 fs (SC-1 reference)"),
    ("2026-11-25_timestep-water-0p5fs", "water, SC-1 at 0.5 fs"),
    ("2026-11-25_timestep-water-0p25fs", "water, SC-1 at 0.25 fs"),
    ("2026-11-27_density-concentration-M1", "0.1, 2, 3 M, SC-4 (density over c)"),
    ("2026-11-27_density-temperature-M1", "1 M at 10 and 50 °C, SC-4 (density over T)"),
    ("2026-11-27_density-slope-3M", "3 M, ζ and EMC ε map"),
]
rows, total_ns, total_runs = "", 0.0, 0
for name, what in STUDIES:
    idx = json.loads((LOCAL / "studies" / name / "index.json").read_text())
    done = [r for r in idx["runs"] if r["state"] == "done"]
    ns = sum((r.get("summary") or {}).get("last_time_ps", 0.0) for r in done) / 1000
    atoms = sorted({r["atoms"] for r in done})
    total_ns += ns
    total_runs += len(done)
    rows += (f"<tr><td>{what}</td><td class='n'>{len(done)}</td><td class='n'>{ns:.1f}</td>"
             f"<td class='n'>{', '.join(str(a) for a in atoms)}</td><td class='note'>{name}</td></tr>")  # fmt: skip
v["run_rows"], v["total_ns"], v["total_runs"] = rows, f"{total_ns:.0f}", str(total_runs)

# ================================================================ successor (7 December): Jo's corrections
# Everything above reproduces the 26 November numbers from the same sources. OLD is the text of that summary,
# rendered by its own template (pinned) from them; every "old text" below must occur in it verbatim.
OLD_REF = "8afb504"  # last change of summary_261126/template.html (section 6 added), the version Jo read
OLD = Template(git_show(OLD_REF, "docs/research/summary_261126/template.html")).safe_substitute(v)
OLD = plain_text(OLD)
v_old = dict(v)

V1 = ROOT / "studies/2026-11-28_v1-viscosity-gk/result"
vis = json.loads((V1 / "viscosity.json").read_text())
tt2 = json.loads((V1 / "transport_t2.json").read_text())
v2 = json.loads((R / "finite-size/v2.json").read_text())
v3 = json.loads((ROOT / "studies/2026-11-28_v3-thermo-consistency/result.json").read_text())
v4 = json.loads((DCT / "v4.json").read_text())
chk = json.loads((R / "summary_261126-corrections/check.json").read_text())
fs1 = json.loads((R / "landesfeind-density/fig_s1_points.json").read_text())["points"]
T0 = 293.15

# --- viscosity (V-1) and the ledger
m1v, emcv = vis["m1"], vis["emc"]
v["eta_m1"], v["eta_emc"] = pm(m1v["eta_mPa_s"], m1v["eta_sd_mPa_s"], 1), pm(emcv["eta_mPa_s"], emcv["eta_sd_mPa_s"], 2)
v["eta_m1_ref"], v["eta_emc_ref"] = f(m1v["eta_ref_mPa_s"]), f(emcv["eta_ref_mPa_s"])
v["eta_m1_x"], v["eta_emc_x"] = f(m1v["ratio_to_reference"], 1), f(emcv["ratio_to_reference"], 1)
v["eta_m1_plateau"] = pm(m1v["plateau_check_mPa_s"], m1v["plateau_check_sem_mPa_s"], 1)
v["eta_t_factor"] = f(m1v["v2_state"]["arrhenius_factor_eta"], 2)
gru = LIT["gruber2026_si1_eta_rho_ec_dmc_emc_vc"]["value"]
v["eta_gruber_1M"] = f(gru["eta_mPas_20C"][gru["c_M"].index(1.0)])
v["eta_v2_low"] = f(v2["fit"]["eta"]["eta_low_mPa_s"], 0)
logan = LIT["logan2018a21_eta_ec_emc_3_7"]
v["logan_checked"] = "checked against the paper" if logan.get("checked_vor") else "transcription not yet checked against the paper"

# --- finite box: V-2's fit (low end) and Yeh-Hummer with V-1's eta (high end)
k_ne_1x = v2["per_size"]["1x"]["kappa_NE"]["mean"]
est, jk = v2["fit"]["estimate"], v2["fit"]["jackknife_se"]
box_lo = est["kappa_NE_inf"] / k_ne_1x - 1
d_sum = tt2["D_li_m2_s"] + tt2["D_pf6_m2_s"]
box_hi = 2 * m1v["yeh_hummer_dD_m2_s"] / d_sum
v["box_lo"], v["box_hi"] = f"{100 * box_lo:.0f}", f"{100 * box_hi:.0f}"
v["dD_yh"] = f(1e11 * m1v["yeh_hummer_dD_m2_s"], 2)
v["L_m1"] = f(m1v["L_nm"], 3)
v["k_ne_inf"] = pm(est["kappa_NE_inf"], jk["kappa_NE_inf"], 3)
v["k_ne_1x"] = f(k_ne_1x, 3)
v["v2_chi2"], v["v2_dof"] = f(v2["fit"]["species"]["chi2"], 1), str(v2["fit"]["species"]["dof"])
v["k_size_z"] = f(abs(v2["fit"]["kappa_size"]["slope_per_inv_nm"]) / v2["fit"]["kappa_size"]["se"], 1)

# --- 1 fs, flexible bonds, on-step Nose-Hoover: one bias (V-3, ADR 0020)
arm = v3["arms"]["nhc-tau0p1"]
dT, dT_se = arm["T_com_minus_T_on"]
crit = v3["criteria"]
v["dT_1fs"] = pm(dT, dT_se, 2)
v["dT_1fs_theory"] = f(2 / 3 * arm["dT_half"][0], 1)
v["dT_couple"] = pm(*crit["coupling part (Nose-Hoover arms, 1 fs), K"]["measured"], 2)
c4 = crit["C4 nhc 0.5 fs: T_com - T_on = (2/3) dT_half"]
v["dT_05"], v["dT_05_theory"] = pm(*c4["measured"], 2), f(c4["predicted"], 2)
v["dT_05_z"] = f((c4["measured"][0] - c4["predicted"]) / c4["measured"][1], 1)
c6 = crit["C6 BAOAB NPT density"]
v["baoab_rho"] = pm(*c6["baoab"], 4)
v["baoab_vs_nhc"] = pm(*c6["baoab_minus_nhc_1fs_pct"], 2)
v["baoab_vs_dt0"] = pm(*c6["baoab_minus_dt0_pct"], 2)
EA = (16.0, 25.0)  # kJ/mol: the range of Jo's feedback (section 2)
v["ea_lehnert"] = f(LIT["lehnert2025_table_s8_eta_fit_logan"]["value"]["Ea_J_per_mol"][1] / 1000, 1)
d_bias = [math.exp(ea / C.GAS_CONSTANT_KJ_PER_MOL_K * dT / T0**2) - 1 for ea in EA]
v["d_bias_lo"], v["d_bias_hi"] = f"{100 * d_bias[0]:.0f}", f"{100 * d_bias[1]:.0f}"
# the same arithmetic with the 2.55 K of Jo's section 2, which ADR 0020's "+6 to +9 %" matches
d_jo = [math.exp(ea / C.GAS_CONSTANT_KJ_PER_MOL_K * 0.75 * 3.4 / T0**2) - 1 for ea in EA]
v["d_jo_lo"], v["d_jo_hi"] = f"{100 * d_jo[0]:.0f}", f"{100 * d_jo[1]:.0f}"

# --- net effect on kappa_NE and on the Onsager kappa
net_lo, net_hi = (1 + box_lo) / (1 + d_bias[1]) - 1, (1 + box_hi) / (1 + d_bias[0]) - 1
v["net_lo"], v["net_hi"] = sf(100 * net_lo, 0), sf(100 * net_hi, 0)
k_t2 = tt2["kappa_NE_reported_S_m"]
v["k_t2_corr"] = f"{f(k_t2 * (1 + net_lo))}–{f(k_t2 * (1 + net_hi))}"
v["k_t2_corr_pct"] = f"{100 * k_t2 * (1 + net_lo) / k_exp:.0f}–{100 * k_t2 * (1 + net_hi) / k_exp:.0f}"
v["k_t2"] = f(k_t2)
k_on, k_on_se = est["kappa_mean"], jk["kappa_mean"]
v["k_on_m1"], v["k_on_m1_frac"] = pm(k_on, k_on_se), f"{100 * k_on / k_exp:.0f}"
v["k_on_m1_x"] = f(k_exp / k_on, 1)
k_on_corr = (k_on / (1 + d_bias[1]), k_on / (1 + d_bias[0]))
v["k_on_m1_corr"] = f"{f(k_on_corr[0])}–{f(k_on_corr[1])}"
v["k_on_m1_corr_x"] = f"{f(k_exp / k_on_corr[1], 1)}–{f(k_exp / k_on_corr[0], 1)}"
v["n_v2_runs"] = str(len(v2["runs"]))
v["ratio_unc"] = pm(est["ratio_uncorrected"], jk["ratio_uncorrected"])
v["ratio_inf"] = pm(est["ratio_corrected"], jk["ratio_corrected"])
kp, kpe = tr["kappa_S_per_m"]["mean"], tr["kappa_S_per_m"]["sem"]
knp, knpe = tr["kappa_NE_S_per_m"]["mean"], tr["kappa_NE_S_per_m"]["sem"]
rp = kp / knp
v["ratio_pilot"] = pm(rp, rp * math.hypot(kpe / kp, knpe / knp))
probe_lo, probe_hi = best["kappa_NE"] * (1 + box_lo), best["kappa_NE"] * (1 + box_hi)
v["probe_corr"] = f"{f(probe_lo)}–{f(probe_hi)}"
v["probe_corr_pct"] = f"{100 * probe_lo / k_exp:.0f}–{100 * probe_hi / k_exp:.0f}"
v["probe_band"] = "above" if probe_lo > 1.15 * k_exp else "not above"

# --- salt-free solvent (V-4), the SI's measured points (Fig. S1), Lehnert's boxes
v["rho0"], v["rho0_dev"] = pm(v4["rho0"]["mean"], v4["rho0"]["se"], 5), sf(v4["rho0_vs_fit_pct"], 2)
v["rho0_ideal"] = sf(v4["ideal_mixing"]["predicted_pct"], 2)
v["rho0_old"] = v_old["rho0_off"]
p20 = {p["c_M"]: p["rho_figure_g_cm3"] for p in fs1 if p["T_C"] == 20}
v["si0"], v["si3"] = f(p20[0.0], 4), f(p20[3.0], 4)
v["rho0_dev_si"] = sf(100 * (v4["rho0"]["mean"] / p20[0.0] - 1), 2)
p3 = pts["3 M, 20 C"]
rho3_si = p20[3.0] + lf["p2"] * (p3["c_mol_l"] - 3.0)  # the marker moved to the box's c along the fit's slope
v["dev3_line"], v["dev3_si"] = sf(p3["dev_pct"], 2), sf(100 * (p3["rho"] / rho3_si - 1), 2)
v["line_vs_si3"] = sf(100 * ((lf["p1"] + 3 * lf["p2"] + lf["p3"] * T0) / p20[3.0] - 1), 2)
vp = v4["v_phi"]
v["vphi0_01"], v["vphi0_1"] = pm(vp["0.1 M"]["v_phi_cm3_mol"], vp["0.1 M"]["se_v_phi"], 1), f(vp["1 M"]["v_phi_cm3_mol"], 1)
v["vphi0_2"], v["vphi0_3"] = f(vp["2 M"]["v_phi_cm3_mol"], 1), f(vp["3 M"]["v_phi_cm3_mol"], 1)
M_salt = v4["salt_molar_mass_g_mol"]
vphi_si3 = (M_salt - 1000 * (p20[3.0] - p20[0.0]) / 3.0) / p20[0.0]
v["vphi_si3"] = f(vphi_si3, 1)
z1 = v4["zeta_1M"]
v["zstar1_new"] = f(z1["zeta_star"], 2)
v["zstar1_old_used"] = f(chk["zeta_star_1M"]["build_py_uses"]["zeta_star"], 2)
v["zstar1_old_printed"] = f(chk["zeta_star_1M"]["summary_prints"]["zeta_star"], 2)
zs3 = [0.75 + (vz["experiment_v_phi_cm3_mol"] - vp["3 M"]["v_phi_cm3_mol"]) / dvz["3M"],
       0.75 + (vphi_si3 - vp["3 M"]["v_phi_cm3_mol"]) / dvz["3M"]]  # fmt: skip
v["zstar3_new"], v["zstar3_si"] = f(zs3[0], 2), f(zs3[1], 2)
li = chk["lehnert_implied"]
v["leh_slope_w"] = pm(*li["slope_weighted_g_cm3_M"], 3)
lp = {p["c_M"]: p for p in li["points"]}
v["leh_bound_01"], v["leh_bound_1"] = f(lp[0.1]["half_step_pct"], 1), f(lp[1.0]["half_step_pct"], 1)
v["leh_bound_3"], v["leh_pair_3"] = f(lp[3.0]["half_step_pct"], 2), f(lp[3.0]["one_pair_pct"], 2)
v["leh_3_in_bounds"] = f(abs(lp[3.0]["dev_pct"]) / lp[3.0]["one_pair_pct"], 1) + "–" + f(abs(lp[3.0]["dev_pct"]) / lp[3.0]["half_step_pct"], 1)
cx = chk["fig3_crossings_M"]
v["cross_m1"], v["cross_leh"] = f(cx["M1 (SC-4)"], 1), f(cx["Lehnert boxes, implied"], 1)
v["zeta_ecc"] = Q["quotes"]["zeta_ecc"]["value"]

# --- water pressure budget (25 November) and the barostat (V-3), quoted
for k in ("w_pmol", "w_warm", "w_rest", "w_tail", "w_patom", "w_baro", "el_baro"):
    v[k] = Q["quotes"][k]["value"]

# --- the corrections: Jo's points (feedback sections 1-5), old text verbatim, new text, how answered
CORR: list[tuple[str, str, str, str, str]] = [  # Jo's section, old text, now, answer, source
    ("1", "finite box (no Yeh–Hummer correction) needs the electrolyte's viscosity, not measured D too low; collective κ unaffected",
     (f"κ<sub>NE</sub> and D up by {v['box_lo']} % (box-size series) to {v['box_hi']} % (Yeh–Hummer with the model's η = {v['eta_m1']} mPa s). "
     f"The Onsager κ shows no resolved size dependence (slope {v['k_size_z']} SE)."), "corrected", "V-1, V-2"),
    ("1", "The known biases point the same way.",
     (f"Not for κ<sub>NE</sub>: the box raises it by {v['box_lo']}–{v['box_hi']} %, the 1 fs bias lowers it by {v['d_bias_lo']}–{v['d_bias_hi']} %; "
     f"net {v['net_lo']} to {v['net_hi']} %. For the Onsager κ only the 1 fs bias is resolved, and correcting it widens the gap."),
     "corrected", "V-2, V-3"),
    ("1", "The gap is in the mobilities, not in the correlations.",
     (f"Withdrawn. M1: κ/κ<sub>NE</sub> = {v['ratio_inf']} at infinite size ({v['ratio_unc']} in the boxes). The correlations lower κ by about a third; "
     "splitting the gap against experiment needs a measured D, and none for EC:EMC is in the ledger."), "corrected", "V-2, V-5"),
    ("1", f"reaches κNE = {v_old['best_k']} S/m ({v_old['best_frac']} %, {v_old['best_in_band']} the band)",
     f"{v['probe_corr']} S/m ({v['probe_corr_pct']} %) with the base model's box correction: {v['probe_band']} the band. Its own η is not measured.",
     "corrected", "V-1, V-2"),
    ("1", "(only the pilot, M0, has an Onsager κ)",
     f"M1 now has one: {v['k_on_m1']} S/m from {v['n_v2_runs']} runs at three box sizes ({v['k_on_m1_frac']} % of measured).",
     "corrected", "V-2"),
    ("1", "Not corrected for box size.",
     f"D at infinite size from the box-size series added to the table; the four species do not follow one 1/L law (χ² {v['v2_chi2']} for {v['v2_dof']}).",
     "corrected", "V-2"),
    ("2", "liquid warmer than displayed",
     (f"One bias, one row: 1 fs with flexible X–H bonds and an on-step thermostat puts the slow modes {v['dT_1fs']} K above the displayed T "
     f"(theory +{v['dT_1fs_theory']}; coupling part {v['dT_couple']} K). Density {v['baoab_vs_nhc']} % low; D +{v['d_bias_lo']} to +{v['d_bias_hi']} % high."),
     "corrected (Jo right)", "V-3, ADR 0020"),
    ("2", "(the 0.5 fs runs treated as unbiased)",
     f"At 0.5 fs the slow modes are still {v['dT_05']} K warm, against +{v['dT_05_theory']} K from theory ({v['dT_05_z']} SE): about twice Jo's +0.85 K. Open.",
     "corrected, cause open", "V-3"),
    ("3a", f"The straight line through the model's points meets c = 0 {v_old['rho0_off']} % above the fit of [1]",
     (f"Measured: the salt-free M1 solvent is {v['rho0']} g/cm³, {v['rho0_dev']} % above the fit ({v['rho0_dev_si']} % above the SI's measured point); "
     f"ideal mixing predicted {v['rho0_ideal']} %. With it V<sub>φ</sub> rises with c: {v['vphi0_01']}, {v['vphi0_1']}, {v['vphi0_2']}, {v['vphi0_3']} cm³/mol at 0.1, 1, 2, 3 M."),
     "corrected", "V-4"),
    ("3b", f"{v_old['sc4_01']} % at 0.1 M, {v_old['sc4_3']} % at 3 M",
     (f"3 M: {v['dev3_line']} % against the line, {v['dev3_si']} % against the SI's measured point (the line lies {v['line_vs_si3']} % above it). "
     "0.1 M: the SI has no measured point there; the line stays the reference."), "corrected", "SI Fig. S1 (SC-8)"),
    ("3c", "if each box sits exactly at its target concentration",
     (f"Lehnert's SI (S1.2) says the ion numbers were matched to equilibrated NPT runs, so the implied densities are their model's, up to the integer ion step "
     f"(±{v['leh_bound_01']} % at 0.1 M, ±{v['leh_bound_1']} % at 1 M, ±{v['leh_bound_3']} % at 3 M). Weighted slope {v['leh_slope_w']} g cm⁻³ M⁻¹."),
     "corrected (assumption removed)", "Lehnert SI S1.2"),
    ("4", "Transference number: no test yet.",
     "Kept, with a band: no pass criterion tighter than ±0.1 for t₊ (fit R² 0.82; EC:EMC has the most scatter). No 300 ns spent on t₊.",
     "kept, with reason", "Jo §4; [1]"),
    ("5", f"Reaching the measured Vφ would need ζ ≈ {v_old['zstar_1']} at 1 M",
     (f"ζ* = {v['zstar1_new']} at 1 M, with V<sub>φ</sub> and ρ<sub>0</sub> both measured at 0.5 fs. The old {v['zstar1_old_used']} mixed a 1 fs density with the 0.5 fs "
     f"intercept; the printed V<sub>φ</sub> gives {v['zstar1_old_printed']}, as Jo computed."), "corrected", "V-4"),
    ("5", "Both models cross the fit near 1–1.5 M",
     f"M1 crosses the fit near {v['cross_m1']} M, Lehnert's boxes near {v['cross_leh']} M.", "corrected", "check.py"),
    ("5", f"{v_old['w_rho_dev']} %), unexplained",
     (f"Budget at Wu's 1.012 g/cm³: molecular pressure {v['w_pmol']} bar, of it warm liquid {v['w_warm']}, open remainder {v['w_rest']}. "
     f"Wu's value is probably the atomic pressure ({v['w_patom']} bar at 1.012 here). In the electrolyte the barostat part is {v['el_baro']}."),
     "corrected, remainder open", "water-pressure, V-3"),
]
rows = ""
for i, (sec, old, new, ans, src) in enumerate(CORR, 1):
    if not old.startswith("("):
        plain = plain_text(old)
        if plain not in OLD:
            sys.exit(f"correction {i}: old text not in the 26 November summary: {plain!r}")
        old_cell = f"“{old}”"
    else:
        old_cell = f"<i>{old[1:-1]}</i>"
    rows += (f"<tr><td class='n'>{i}</td><td>§{sec}</td><td class='old'>{old_cell}</td><td>{new}</td>"
             f"<td>{ans}</td><td class='note'>{src}</td></tr>")  # fmt: skip
v["corr_rows"], v["n_corr"] = rows, str(len(CORR))
v["old_ref"] = OLD_REF

# --- tables of the successor (same keys as before, new rows)
el.append(("M1, BAOAB at 1 fs (V-3, 2.5 ns)", "M1", *c6["baoab"], 3, "1 fs"))
rows = ""
for label, m, rho, se, n, dt in el:
    dev = 100 * (rho / rho_lf - 1)
    rows += (f"<tr><td>{label}</td><td class='n'>{dt}</td><td class='n'>{n}</td>"
             f"<td class='n'>{pm(rho, se, 4)}</td><td class='n'>{sf(dev, 2)} %</td></tr>")  # fmt: skip
v["el_rows"] = rows
v["baoab_dev"] = sf(100 * (c6["baoab"][0] / rho_lf - 1), 2)
dens_rows.append(("1 M: M1, BAOAB 1 fs (V-3)", "M1", 100 * (c6["baoab"][0] / rho_lf - 1), 100 * c6["baoab"][1] / rho_lf, "fit", "1 fs"))
dens_rows.append(("M1 solvent, no salt (V-4)", "M1", v4["rho0_vs_fit_pct"], 100 * v4["rho0"]["se"] / v4["landesfeind_c0_20C"], "fit", "0.5 fs"))

kap.insert(4, ("box-size series, 7 × 10 ns NVT (V-2)", "M1", "κ", k_on, k_on_se, len(v2["runs"])))
kap.insert(5, ("box-size series, infinite size (V-2)", "M1", "κ_NE", est["kappa_NE_inf"], jk["kappa_NE_inf"], len(v2["runs"])))
rows = ""
for label, m, kind, val, se, n in kap:
    kind_html = "κ<sub>NE</sub>" if kind == "κ_NE" else "κ"
    rows += (f"<tr><td>{label}</td><td>{m}</td><td>{kind_html}</td><td class='n'>{n}</td>"
             f"<td class='n'>{pm(val, se)}</td><td class='n'>{f(val / k_exp, 2)}</td></tr>")  # fmt: skip
v["k_rows"] = rows

ps = v2["per_size"]
D.append(("V-2 M1, 1× box (3 runs, NVT)", {k: ps["1x"][f"D_{k}"]["mean"] for k in ("Li", "PF6", "EC", "EMC")}))
D.append(("V-2 M1, infinite size (fit)", {k: est[f"Dinf_{k}"] for k in ("Li", "PF6", "EC", "EMC")}))
drows = ""
for label, dd in D:
    drows += f"<tr><td>{label}</td>" + "".join(f"<td class='n'>{f(dd[k] * 1e11, 1)}</td>" for k in ("Li", "PF6", "EC", "EMC")) + "</tr>"
v["d_rows"] = drows

# runs added since 26 November (V-1 to V-4); V-1 and V-2 count analysed time, V-4 run length
rows = ""
for what, n_runs, ns, atoms, name in (
    ("1 M and EMC, Green–Kubo η (V-1)", m1v["runs"] + emcv["runs"], (m1v["analysed_ps"] + emcv["analysed_ps"]) / 1000,
     "", "2026-11-28_v1-viscosity-gk (ns analysed)"),
    ("1 M, box-size series NVT (V-2)", len(v2["runs"]), sum(r["analysed_ps"] for r in v2["runs"]) / 1000,
     ", ".join(str(a) for a in sorted({r["n_atoms"] for r in v2["runs"]})), "2026-11-28_box-size-1M (ns analysed)"),
    ("1 M, thermostat arms (V-3)", len(v3["arms"]), None, "", "2026-11-28_v3-thermo-consistency"),
):  # fmt: skip
    ns_cell = f"{ns:.1f}" if ns is not None else "—"
    rows += (f"<tr><td>{what}</td><td class='n'>{n_runs}</td><td class='n'>{ns_cell}</td>"
             f"<td class='n'>{atoms}</td><td class='note'>{name}</td></tr>")  # fmt: skip
for name, what in (("2026-11-28_solvent-density-M1", "M1 solvent without salt (V-4)"),):
    idx = json.loads((LOCAL / "studies" / name / "index.json").read_text())
    done = [r for r in idx["runs"] if r["state"] == "done"]
    ns = sum((r.get("summary") or {}).get("last_time_ps", 0.0) for r in done) / 1000
    rows += (f"<tr><td>{what}</td><td class='n'>{len(done)}</td><td class='n'>{ns:.1f}</td>"
             f"<td class='n'>{', '.join(str(a) for a in sorted({r['atoms'] for r in done}))}</td><td class='note'>{name}</td></tr>")  # fmt: skip
v["run_rows_new"] = rows

# ---------------------------------------------------------------- figures
plt.rcParams.update({"svg.fonttype": "none", "font.family": "sans-serif", "font.sans-serif": ["DejaVu Sans"],
    "font.size": 8.5, "axes.edgecolor": MUTED, "axes.labelcolor": INK, "xtick.color": MUTED, "ytick.color": MUTED,
    "axes.spines.top": False, "axes.spines.right": False, "axes.spines.left": False, "axes.grid": True,
    "axes.grid.axis": "x", "grid.color": GRID, "grid.linewidth": 0.6, "axes.axisbelow": True,
    "text.color": INK})  # fmt: skip
COL = {"M0": BLUE, "M1": ORANGE, "W": AQUA}
NAME = {"M0": "M0 (LigParGen solvents)", "M1": "M1 (OPLS-AA EC)", "W": "SPC/Fw water"}


def svg(fig) -> str:
    buf = io.StringIO()
    fig.savefig(buf, format="svg", bbox_inches="tight")
    plt.close(fig)
    s = buf.getvalue()
    return s[s.index("<svg") :]


fig, ax = plt.subplots(figsize=(6.6, 3.5))
ax.axvspan(-2, 2, color=BAND, zorder=0, lw=0)
ax.axvline(0, color=MUTED, lw=0.8)
n = len(dens_rows)
for i, (label, m, dev, se, ref, _dt) in enumerate(dens_rows):
    y = n - 1 - i
    ax.errorbar(dev, y, xerr=2 * se if se else None, fmt="o", ms=6.5, color=COL[m], mec="white",
                mew=1.2, elinewidth=1.4, capsize=0, zorder=3)  # fmt: skip
ax.set_yticks(range(n))
ax.set_yticklabels([r[0] for r in reversed(dens_rows)])
ax.set_xlabel("simulated density − reference (%)")
ax.set_xlim(-4.2, 4.2)
ax.text(1.95, n - 0.35, "±2 % (solvent criterion)", ha="right", va="bottom", fontsize=7.5, color=MUTED)
for m in ("M0", "M1", "W"):
    ax.plot([], [], "o", ms=6.5, color=COL[m], mec="white", label=NAME[m])
ax.legend(frameon=False, fontsize=7.5, loc="lower left", bbox_to_anchor=(0.0, 1.0), ncol=3)
ax.set_ylim(-0.7, n - 0.1)
v["fig_density"] = svg(fig)

fig, ax = plt.subplots(figsize=(6.6, 2.9))
ax.axvspan(0.85 * k_exp, 1.15 * k_exp, color=BAND, zorder=0, lw=0)
ax.axvline(k_exp, color=INK, lw=1.2)
ax.text(1.15 * k_exp + 0.01, len(kap) - 0.45, f"measured {f(k_exp)} S/m\n±15 % criterion", ha="left", va="bottom",
        fontsize=7.5, color=INK)  # fmt: skip
for i, (label, m, kind, val, se, _n) in enumerate(kap):
    y = len(kap) - 1 - i
    filled = kind == "κ"
    ax.errorbar(val, y, xerr=2 * se, fmt="D" if filled else "o", ms=6.5, color=COL[m],
                mfc=COL[m] if filled else "white", mec=COL[m], mew=1.6, elinewidth=1.4, capsize=0, zorder=3)  # fmt: skip
ax.set_yticks(range(len(kap)))
ax.set_yticklabels([f"{r[0]} — {'κ' if r[2] == 'κ' else 'κ_NE'}" for r in reversed(kap)])
ax.set_xlabel("conductivity at 1 M, 20 °C (S/m); bars ±2 SE")
ax.set_xlim(0, 1.2)
ax.set_ylim(-0.6, len(kap) + 0.1)
for m in ("M0", "M1"):
    ax.plot([], [], "o", ms=6.5, color=COL[m], label=NAME[m])
ax.plot([], [], "D", ms=6, color=MUTED, label="κ (Onsager, all correlations)")
ax.plot([], [], "o", ms=6, mfc="white", mec=MUTED, mew=1.6, label="κ_NE (no correlations)")
ax.legend(frameon=False, fontsize=7.3, loc="lower left", bbox_to_anchor=(0.0, 1.08), ncol=4)
v["fig_kappa"] = svg(fig)

fig, ax = plt.subplots(figsize=(6.6, 2.9))
ax.grid(axis="y", color=GRID, lw=0.6)
LF_ERR = float(Q["quotes"]["lf_err"]["value"].split("±")[1].split()[0])  # the fit's own uncertainty, %
ax.grid(axis="x", visible=False)
ax.axhspan(-LF_ERR, LF_ERR, color=BAND, zorder=0, lw=0)
ax.axhline(0, color=MUTED, lw=0.8)
ax.errorbar(cs, [x[2] for x in leh], yerr=[lp[c]["half_step_pct"] for c in cs], fmt="s", ms=9, mfc="none", mec=MUTED,
            mew=1.5, ecolor=MUTED, elinewidth=1.0, capsize=0, zorder=5,
            label="Lehnert 2025 boxes, implied; bars: integer ion step [2]")  # fmt: skip
si = sorted(p20.items())
ax.plot([c for c, _ in si], [100 * (r / (lf["p1"] + lf["p2"] * c + lf["p3"] * T0) - 1) for c, r in si], "o", ms=8,
        mfc="none", mec=INK, mew=1.4, zorder=6, label="measured points of [1], 20 °C (SI Fig. S1)")  # fmt: skip
ax.plot(0.0, v4["rho0_vs_fit_pct"], "o", ms=7, color=ORANGE, mec="white", mew=1.2, zorder=4)
ax.annotate("no salt (V-4)", (0.0, v4["rho0_vs_fit_pct"]), xytext=(5, 9), textcoords="offset points", va="bottom",
            fontsize=7.3, color=MUTED)  # fmt: skip
ax.set_ylim(-3.6, 4.0)  # Lehnert's 0.1 M bar (half an ion pair of nine) runs off the axis; the caption says so
own = sorted((p["c_mol_l"], p["dev_pct"]) for k, p in pts.items() if k.endswith("20 C"))
ax.plot([x[0] for x in own], [x[1] for x in own], "o", ms=7, color=ORANGE, mec="white", mew=1.2, zorder=4,
        label="this work, M1, NPT (SC-4)")  # fmt: skip
for z, mk in (("zeta_0.65", "v"), ("zeta_0.85", "^")):
    c3 = vz["3M"]["runs"][z.split("_")[1]]["c_mol_l"]
    rho3 = s3["rho_3M"][z]
    dev3 = 100 * (rho3 / (lf["p1"] + lf["p2"] * c3 + lf["p3"] * 293.15) - 1)
    ax.plot(c3, dev3, mk, ms=6, mfc="white", mec=ORANGE, mew=1.5, zorder=4)
    ax.annotate(f"ζ = {z.split('_')[1]}", (c3, dev3), xytext=(7, 0), textcoords="offset points", va="center",
                fontsize=7.3, color=MUTED)  # fmt: skip
ax.set_xlabel("LiPF₆ concentration c (mol/L), 20 °C")
ax.set_ylabel("density − fit of [1] (%)")
ax.set_xlim(-0.12, 3.45)
ax.text(2.05, LF_ERR + 0.05, f"±{LF_ERR:g} % (uncertainty of the fit)", fontsize=7.3, color=MUTED, va="bottom")
ax.legend(frameon=False, fontsize=7.5, loc="lower left", bbox_to_anchor=(0.0, 1.0), ncol=2)
v["fig_rho_c"] = svg(fig)

# ---------------------------------------------------------------- page
git = subprocess.run(["git", "-C", str(ROOT), "rev-parse", "--short=12", "HEAD"], capture_output=True, text=True, check=True).stdout.strip()
v["date"], v["build_id"], v["sc1_ref"] = date.today().isoformat(), git, SC1_REF
html = Template((HERE / "template.html").read_text(encoding="utf-8")).substitute(v)
OUT.mkdir(exist_ok=True)
(OUT / "summary.html").write_text(html, encoding="utf-8")
chrome = shutil.which("chromium") or sys.exit("no chromium; summary.html is written")
subprocess.run([chrome, "--headless", "--disable-gpu", "--no-pdf-header-footer", f"--print-to-pdf={OUT / 'summary.pdf'}",
                (OUT / "summary.html").as_uri()], check=True, capture_output=True)  # fmt: skip
print("wrote", OUT / "summary.pdf")
