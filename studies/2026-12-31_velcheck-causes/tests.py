"""Step 3: small tests of the causes in hypotheses.md against numbers that already exist.

Reads the M1 control's result.json and the literature ledger; writes tests.json. No simulation, no
trajectory. Needs scipy: ucmd-builder/.venv/bin/python studies/2026-12-31_velcheck-causes/tests.py
Planned in hypotheses.md: (a) to (e). Added afterwards, marked "added" in the output: the growth of the
error seen by conductivity and Nernst-Einstein, the apparent temperature of the neat liquids, and the
relation between cohesion and viscosity over other groups' DMC models.
"""

import json
from pathlib import Path

import numpy as np
from scipy.constants import R, k
from scipy.optimize import brentq, curve_fit

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
T0 = 273.15

# Literature values read for step 5, as printed. (D in 1e-10 m2/s, eta in mPa s, T in K)
# DMC models: J. Chem. Theory Comput. 2026, 10.1021/acs.jctc.6c00942, Tables 1 and 2 (their D includes Yeh-Hummer).
DMC_MODELS = {
    "OPLS-AA/CM1A": {"dHvap": 51.61, "eta": 1.37, "eta_err": 0.30, "D": 7.5, "D_err": 0.3},
    "GAFF2": {"dHvap": 44.72, "eta": 0.91, "eta_err": 0.13, "D": 13.4, "D_err": 0.2},
    "GROMOS 54A7": {"dHvap": 53.39, "eta": 1.20, "eta_err": 0.36, "D": 9.2, "D_err": 0.4},
    "AFM": {"dHvap": 36.49, "eta": 0.59, "eta_err": 0.06, "D": 23.1, "D_err": 0.5},
}
DMC_EXP = {"dHvap": 37.75, "eta": 0.55}
# TraPPE-UA DMC at 303 K: Luo 2023, 10.1021/acs.jpcb.2c06993, Table 2 (with Yeh-Hummer).
TRAPPE_DMC = {"T": 303.0, "eta": 0.603, "eta_err": 0.014, "D": 25.918, "D_err": 0.457}
EMC_EXP = {"dHvap": 40.35, "eta": 0.65}


def vft(t, a, b, t0):
    """ln eta = a + b / (T - T0)."""
    return a + b / (t - t0)


def shift(value, curve, t):
    """Temperature at which the measured curve has this value, minus t."""
    return brentq(lambda x: curve(x) - np.log(value), 190.0, 360.0) - t


def shift_with_error(value, err, curve, t):
    """Shift and its error from +- one standard error of the value."""
    s = shift(value, curve, t)
    return s, abs(
        shift(value * np.exp(err / value), curve, t) - shift(value * np.exp(-err / value), curve, t)
    ) / 2


def constant_fit(y, e):
    """Weighted mean, its error, chi2 against a constant."""
    y, w = np.asarray(y), 1 / np.asarray(e) ** 2
    m = float(np.sum(w * y) / np.sum(w))
    return {
        "mean": m,
        "err": float(np.sum(w) ** -0.5),
        "chi2": float(np.sum(w * (y - m) ** 2)),
        "dof": len(y) - 1,
    }


def radius_nm(t, eta, d):
    """Stokes-Einstein (stick) radius from eta in mPa s and D in 1e-10 m2/s."""
    return k * t / (6 * np.pi * eta * 1e-3 * d * 1e-10) * 1e9


def main():
    led = json.loads((ROOT / "docs/research/summary/literature.json").read_text())["entries"]
    m1 = json.loads(
        (ROOT / "studies/2026-12-21_gruber-m1-control-A1/result/result.json").read_text()
    )
    grid = led["gruber2026_si1_eta_rho_grid"]["value"]
    sig = led["gruber2026_si1_sigma_grid"]["value"]
    i1 = grid["c_mol_L"].index(1)
    out = {}

    # measured curves at 1 M
    te = np.array(grid["T_degC"]) + T0
    ee = np.array([grid["eta_mPas"][str(x)][i1] for x in grid["T_degC"]])
    re = np.array([grid["rho_g_cm3"][str(x)][i1] for x in grid["T_degC"]])
    p, _ = curve_fit(vft, te, np.log(ee), p0=(-3, 600, 150), maxfev=20000)
    ts = np.array(sig["T_degC"]) + T0
    se = np.array([sig["sigma_mS_cm"][str(x)][i1] for x in sig["T_degC"]])
    q, _ = curve_fit(vft, ts, np.log(se), p0=(6, -500, 150), maxfev=20000)

    def eta_curve(t):
        return vft(t, *p)

    def sig_curve(t):
        return vft(t, *q)

    drho = np.polyfit(te, re, 1)
    out["measured_fits"] = {
        "eta_vft": list(p),
        "eta_worst_residual_ln": float(np.max(np.abs(np.log(ee) - eta_curve(te)))),
        "sigma_vft": list(q),
        "rho_slope_per_K": float(drho[0]),
        "lowest_measured_T_K": float(te.min()),
    }

    # (a) temperature shift and energy scale, (b) constant factor
    temps = [45, 25, 10, -5, -20]
    rows = {}
    for t in temps:
        pt = m1["points"][str(t)]
        tk = t + T0
        eta, err = pt["eta"]["eta_mPa_s"], pt["eta"]["eta_sd_mPa_s"]
        s, ds = shift_with_error(eta, err, eta_curve, tk)
        rho = pt["rho_g_cm3"]["mean"]
        rows[t] = {
            "eta": eta,
            "err": err,
            "ratio": eta / pt["measured"]["eta_mPa_s"],
            "dT_eta_K": s,
            "dT_eta_err": ds,
            "extrapolated": bool(tk + s < te.min()),
            "lambda_eta": tk / (tk + s),
            "lambda_err": tk / (tk + s) ** 2 * ds,
            "dT_rho_K": float((rho - pt["measured"]["rho_g_cm3"]) / drho[0]),
            "rho_excess_expected_from_dT_eta_percent": float(100 * drho[0] * s / rho),
            "plateau_check": pt["eta"]["plateau_check_mPa_s"],
            "dT_plateau_check_K": shift(pt["eta"]["plateau_check_mPa_s"], eta_curve, tk),
        }
        # below 25 C the study does not report sigma; the shift is then a cross-check (added)
        v = pt["transport"]["sigma_mS_cm"]
        s2, ds2 = shift_with_error(v["mean"], v["se"], sig_curve, tk)
        rows[t] |= {
            "sigma_reported_by_the_study": pt["transport_reported"],
            "dT_sigma_K": s2,
            "dT_sigma_err": ds2,
            "lambda_sigma": tk / (tk + s2),
        }
    out["M1_per_T"] = rows
    r = list(rows.values())
    rel = [x["err"] / x["eta"] for x in r]
    out["constant_factor"] = constant_fit([np.log(x["ratio"]) for x in r], rel)
    out["constant_shift_K"] = constant_fit([x["dT_eta_K"] for x in r], [x["dT_eta_err"] for x in r])
    out["constant_lambda"] = constant_fit(
        [x["lambda_eta"] for x in r], [x["lambda_err"] for x in r]
    )
    out["measured_at_other_salt"] = {
        str(c): constant_fit(
            [
                np.log(x["eta"] / grid["eta_mPas"][str(t)][grid["c_mol_L"].index(c)])
                for t, x in rows.items()
            ],
            rel,
        )
        for c in (1.5, 1.75, 2)
    }

    # (c) Arrhenius energies over all five temperatures and over the warm and cold halves
    def ea(tt, ln, e):
        x = 1 / (R * (np.asarray(tt) + T0))
        c, cov = np.polyfit(x, ln, 1, w=1 / np.asarray(e), cov="unscaled")
        return [c[0] / 1000, float(np.sqrt(cov[0, 0])) / 1000]

    lnm = [np.log(x["eta"]) for x in r]
    lne = [np.log(grid["eta_mPas"][str(t)][i1]) for t in temps]
    out["Ea_eta_kJ_mol"] = {
        "M1_all": ea(temps, lnm, rel),
        "M1_warm": ea(temps[:3], lnm[:3], rel[:3]),
        "M1_cold": ea(temps[2:], lnm[2:], rel[2:]),
        "measured_all": ea(temps, lne, rel)[0],
        "measured_warm": ea(temps[:3], lne[:3], rel[:3])[0],
        "measured_cold": ea(temps[2:], lne[2:], rel[2:])[0],
    }

    # (d) D*eta per species; (e) order of the solvents in one box
    uch = led["nmr_uchida2021_diffusion_ec_dmc"]["value"]
    se_tab = {}
    j = uch["LiPF6"]["x_EC"].index(0.355)
    for sp in ("Li", "PF6", "EC", "DMC"):
        d, e = uch["LiPF6"][f"D_{sp}"][j], uch["LiPF6"]["viscosity"][j]
        se_tab[f"measured 1 mol/kg EC:DMC x_EC 0.355, {sp}"] = {
            "D_eta": d * e,
            "a_nm": radius_nm(298, e, d),
        }
    se_tab["measured neat DMC 298 K"] = {"D_eta": 24.8 * 0.57, "a_nm": radius_nm(298, 0.57, 24.8)}
    pt = m1["points"]["25"]["transport"]
    yh = pt["yeh_hummer_dD_1e-10_m2_s"]
    eta25, err25 = rows[25]["eta"], rows[25]["err"]
    dd = {}
    for sp, v in pt["D_1e-10_m2_s"].items():
        dd[sp] = (v["mean"], v["se"])
        d = v["mean"] + yh
        se_tab[f"M1 Gruber 25 C, {sp}"] = {
            "D_eta": d * eta25,
            "rel_err": float(np.hypot(v["mean"] * err25 / eta25, v["se"]) / d),
            "a_nm": radius_nm(298.15, eta25, d),
        }
    se_tab["M1 neat EMC 25 C"] = {
        "D_eta": (3.952 + 0.79) * 1.80,
        "rel_err": 3.952 / 4.742 * 0.13 / 1.80,
        "a_nm": radius_nm(298.15, 1.80, 4.742),
    }
    for name, m in DMC_MODELS.items():
        se_tab[f"{name} DMC (other group)"] = {
            "D_eta": m["D"] * m["eta"],
            "rel_err": float(np.hypot(m["eta_err"] / m["eta"], m["D_err"] / m["D"])),
            "a_nm": radius_nm(298.15, m["eta"], m["D"]),
        }
    m = TRAPPE_DMC
    se_tab["TraPPE-UA DMC 303 K (other group)"] = {
        "D_eta": m["D"] * m["eta"],
        "a_nm": radius_nm(m["T"], m["eta"], m["D"]),
    }
    out["D_eta_1e-10_m2_s_mPa_s"] = se_tab

    ec, dmc = dd["EC"], dd["DMC"]
    q0 = ec[0] / dmc[0]
    out["order_EC_over_DMC"] = {
        "M1_as_simulated": q0,
        "err": float(q0 * np.hypot(ec[1] / ec[0], dmc[1] / dmc[0])),
        "M1_with_yeh_hummer": (ec[0] + yh) / (dmc[0] + yh),
        "measured_with_salt": [
            a / b for a, b in zip(uch["LiPF6"]["D_EC"][1:], uch["LiPF6"]["D_DMC"][1:], strict=True)
        ],
        "measured_no_salt": [
            a / b
            for a, b in zip(uch["solvent"]["D_EC"][1:], uch["solvent"]["D_DMC"][1:], strict=True)
        ],
        "x_EC_with_salt": uch["LiPF6"]["x_EC"][1:],
    }

    # added: growth of the error on cooling without the viscosity integral. The study itself does not
    # report transport below 25 C (runs too short for free diffusion), so this is a cross-check only.
    grow = {}
    for t in temps:
        tr, meas = m1["points"][str(t)]["transport"], m1["points"][str(t)]["measured"]
        grow[t] = {
            "reported_by_the_study": m1["points"][str(t)]["transport_reported"],
            "sigma_NE_over_measured": tr["sigma_NE_mS_cm"]["mean"] / meas["sigma_mS_cm"],
            "se": tr["sigma_NE_mS_cm"]["se"] / meas["sigma_mS_cm"],
            "sigma_over_measured": tr["sigma_mS_cm"]["mean"] / meas["sigma_mS_cm"],
            "ionicity": tr["ionicity"]["mean"],
        }
    out["added_growth_from_conductivity"] = grow

    # added: the temperature error that each neat liquid would ask for. Excess of the model from
    # pattern.md rows 14, 15, 18, 19, 20; expansion of DMC from Pereiro 2004, of EC from its values at
    # 39 C (row 20) and 45 C; EMC gets DMC's (assumption). dHvap/dT 0.05 kJ/mol/K as in hypotheses.md.
    dmc_rho = led["density_dmc_pereiro2004"]["value"]
    a_dmc = (dmc_rho["293.15"][0] - dmc_rho["303.15"][0]) / 10 / dmc_rho["298.15"][0]
    ec45 = led["density_dmc_emc_ec_fluid2018"]["value"]["EC 318.15"][0]
    a_ec = (1321.4 - ec45) / 6 / 1321.4
    out["added_apparent_dT_neat_K"] = {
        n: {"from_density": -x / 100 / a, "from_dHvap": -h / 0.05}
        for n, x, a, h in (
            ("EMC", 2.8, a_dmc, 54.56 - 40.35),
            ("DMC", 2.3, a_dmc, 50.23 - 38.02),
            ("EC", -0.17, a_ec, 64.36 - 60.96),
        )
    }

    # added: cohesion against viscosity over four models of neat DMC run by one other group
    xe = 54.56 - EMC_EXP["dHvap"]
    out["added_cohesion_to_viscosity"] = {"found_factor_for_M1_EMC": 1.80 / EMC_EXP["eta"]}
    for label, names in (
        ("4 models", list(DMC_MODELS)),
        ("3 models, OPLS-AA left out", [n for n in DMC_MODELS if not n.startswith("OPLS")]),
    ):
        ms = [DMC_MODELS[n] for n in names]
        x = np.array([m["dHvap"] - DMC_EXP["dHvap"] for m in ms])
        y = np.array([np.log(m["eta"] / DMC_EXP["eta"]) for m in ms])
        e = np.array([m["eta_err"] / m["eta"] for m in ms])
        slope = float(np.sum(x * y / e**2) / np.sum(x**2 / e**2))
        ds = float(np.sum(x**2 / e**2) ** -0.5)
        out["added_cohesion_to_viscosity"][label] = {
            "slope_ln_eta_per_kJ_mol": slope,
            "slope_err": ds,
            "chi2": float(np.sum(((y - slope * x) / e) ** 2)),
            "predicted_factor_for_M1_EMC": float(np.exp(slope * xe)),
            "range_1se": [float(np.exp((slope - ds) * xe)), float(np.exp((slope + ds) * xe))],
        }
    (HERE / "tests.json").write_text(json.dumps(out, indent=1) + "\n")
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
