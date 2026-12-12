"""Build targets.json: the experimental reference values of the measurable set T1-T8 (POL-T).

    python3 -I build_targets.py            # writes targets.json next to this file
    python3 -I build_targets.py --check    # exits non-zero if targets.json is not what this script builds

Every number comes from the literature ledger, docs/research/summary/literature.json (publication.md
rule 3). Rows are a printed value copied from a ledger entry (kind "measured", or "quoted" when the
paper we read only quotes another one's measurement), a value computed here from a printed fit equation and its printed parameters (kind "fit"; the row names the
equation and the ledger entry of the parameters), a value we derived from printed numbers (kind
"derived"), or a gap (kind "gap", value null). Nothing is typed in by hand except the state points,
the unit conversions and the plan's bands (docs/design/polarizability.md §2, approved 2026-12-09).

Units of the table: density g/cm3, viscosity mPa s, conductivity S/m, diffusion coefficients m2/s,
enthalpy kJ/mol, transference number, TDF and permittivity dimensionless. Conversions used:
1 mS/cm = 0.1 S/m, 1 cm2/s = 1e-4 m2/s, 1 kg/m3 = 1e-3 g/cm3, 1 cP = 1 mPa s (all exact).

Standard library only.
"""

from __future__ import annotations

import json
import math
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
LEDGER_PATH = ROOT / "docs" / "research" / "summary" / "literature.json"
OUT = HERE / "targets.json"

sys.path.insert(0, str(ROOT / "tools" / "thermo"))
from goldberg_dh import R  # J/(mol K), CODATA 2018, the one copy in tools/

ZERO_CELSIUS_K = 273.15  # exact, by the definition of the Celsius scale

LIT = json.loads(LEDGER_PATH.read_text(encoding="utf-8"))["entries"]

SYSTEM = "LiPF6 in EC:EMC 3:7 w:w"
C_GRID = (0.5, 1.0, 1.5, 2.0)  # mol/L, plan §2 / §6
T_GRID = (10, 20, 30, 40)  # C, plan §2 / §6

BANDS = {
    "T1": {"quantity": "density", "band": "+-1 %", "relative": 0.01},
    "T2": {"quantity": "viscosity", "band": "+-20 %", "relative": 0.20},
    "T3": {"quantity": "conductivity (full Onsager, ions at +-1)", "band": "+-15 %", "relative": 0.15},
    "T4": {"quantity": "transference number t+ (Newman, solvent frame)", "band": "+-0.1", "absolute": 0.1},
    "T5": {"quantity": "thermodynamic factor", "band": "+-25 %", "relative": 0.25},
    "T6": {"quantity": "self-diffusion D+, D- (and solvents)", "band": "+-20 %", "relative": 0.20},
    "T7": {
        "quantity": "neat solvents: density, enthalpy of vaporization, viscosity",
        "band": "density +-1 %, enthalpy of vaporization +-1 kJ/mol, viscosity +-20 %",
        "density_relative": 0.01,
        "dh_vap_absolute_kJ_mol": 1.0,
        "viscosity_relative": 0.20,
    },
    "T8": {"quantity": "static dielectric constant of the neat solvents", "band": "+-15 %", "relative": 0.15},
}


def v(entry: str) -> dict:
    return LIT[entry]["value"]


def sig(x: float | None, n: int = 6) -> float | None:
    """Round to n significant digits (only to drop float noise; the printed inputs have 3-4)."""
    if x is None or x == 0:
        return x
    return round(x, n - 1 - math.floor(math.log10(abs(x))))


# ---------------------------------------------------------------- fit equations, as printed


def density_eq_s1(p: dict, c: float, t_k: float) -> float:
    """Landesfeind 2019 SI Eq. S1: rho = p1 + p2 c + p3 T, g/cm3 (c in mol/L, T in K)."""
    return p["p1"] + p["p2"] * c + p["p3"] * t_k


def kappa_eq15(p: dict, c: float, t_k: float) -> float:
    """Landesfeind 2019 Eq. 15, returned in S/m (the equation gives mS/cm)."""
    e = math.exp(1000.0 / t_k)
    ms_cm = (
        p["p1"] * (1 + (t_k - p["p2"])) * c
        * (1 + p["p3"] * math.sqrt(c) + p["p4"] * (1 + p["p5"] * e) * c)
        / (1 + c**4 * (p["p6"] * e))
    )  # fmt: skip
    return ms_cm * 0.1


def dpm_eq18(p: dict, c: float, t_k: float) -> float:
    """Landesfeind 2019 Eq. 18, binary diffusion coefficient, returned in m2/s (printed in 1e-6 cm2/s)."""
    d = p["p1"] * math.exp(p["p2"] * c) * math.exp(p["p3"] / t_k) * math.exp(p["p4"] / t_k * c)
    return d * 1e-6 * 1e-4


def quad_eq21_22(p: dict, c: float) -> float:
    """Landesfeind 2019 Eqs. 21 (TDF) and 22 (t+): p1 c^2 + p2 c + p3, Table III at one temperature."""
    return p["p1"] * c**2 + p["p2"] * c + p["p3"]


def rounding(f, p: dict, *state: float) -> float:
    """Worst-case change of f when every printed parameter moves half a unit in its third digit.

    All Landesfeind parameters are printed with three significant digits. This is the error we add
    by evaluating the printed fit; it is not the fit's own uncertainty.
    """
    base = f(p, *state)
    total = 0.0
    for k in (k for k in p if k.startswith("p")):
        half = 0.5 * 10.0 ** (math.floor(math.log10(abs(p[k]))) - 2)
        total += max(abs(f({**p, k: p[k] + d}, *state) - base) for d in (half, -half))
    return total


def bounds(p: dict) -> str:
    return ", ".join(f"{k} +-{b} %" for k, b in p["bounds_percent"].items())


def nyman_kappa_eq22(c: float) -> float:
    """Nyman 2008 Eq. 22 at 25 C: (A1 c^3 + A2 c^1.5 + A3 c) * 0.1 S/m (A in 1e-1 S dm^x mol^-y)."""
    a = v("nyman2008_kappa_eq22_ec_emc_25C")
    return (a["A1"][0] * c**3 + a["A2"][0] * c**1.5 + a["A3"][0] * c) * 0.1


def nyman_poly(which: str, c: float) -> float:
    """Nyman 2008 Table 3 polynomials: 'D_tilde_m2_s' (m2/s) or 'tplus_EC_EMC'."""
    q = v("nyman2008_table3_transport_25C")[which]
    return sum(coef * c ** int(k[1:]) for k, coef in q.items())


def nyman_tdf(c: float) -> float:
    """Nyman 2008: the (1 - t+) TDF polynomial as Fig. 9 prints it, over 1 - t+ (Table 3)."""
    q = v("nyman2008_table3_transport_25C")["TDF_numerator_fig9"]
    return sum(coef * c ** int(k[1:]) for k, coef in q.items()) / (1 - nyman_poly("tplus_EC_EMC", c))


def dh_vap_antoine(entry: str, t_k: float) -> float:
    """Ideal-gas Clausius-Clapeyron from a printed Antoine fit log10(p/Pa) = A - B/(T + C), kJ/mol.

    Same relation as tools/thermo/goldberg_dh.py, here from the ledger's parameters.
    """
    p = v(entry)
    return R * math.log(10.0) * p["B"] * t_k**2 / (t_k + p["C"]) ** 2 / 1000.0


# ---------------------------------------------------------------- rows


ROWS: list[dict] = []


def row(target, quantity, system, value, unit, ledger_id, kind, primary, *, c=None, m=None, t_c=None,
        uncertainty=None, equation=None, note=None):  # fmt: skip
    assert ledger_id is None or ledger_id in LIT, ledger_id
    ROWS.append(
        {
            "target": target,
            "quantity": quantity,
            "system": system,
            "c_mol_per_L": c,
            "molality_mol_per_kg": m,
            "T_C": t_c,
            "value": sig(value),
            "unit": unit,
            "uncertainty": uncertainty,
            "kind": kind,
            "primary": primary,
            "equation": equation,
            "ledger_id": ledger_id,
            "note": note,
        }
    )


def k_to_c(t_k: float) -> float:
    return round(t_k - ZERO_CELSIUS_K, 2)


# T1 density -------------------------------------------------------------------------------
LF_RHO = v("landesfeind2019_density_fit_ec_emc_3_7")
LF_KAPPA = v("landesfeind2019_kappa_eq15_ec_emc")
LF_DPM = v("landesfeind2019_dpm_eq18_ec_emc")
LF_T3 = v("landesfeind2019_table3_eq21_eq22_ec_emc")
for c in C_GRID:
    for t in T_GRID:
        row("T1", "density", SYSTEM, density_eq_s1(LF_RHO, c, t + ZERO_CELSIUS_K), "g/cm3",
            "landesfeind2019_density_fit_ec_emc_3_7", "fit", True, c=c, t_c=t,
            uncertainty=f"printed-digit rounding up to +-{rounding(density_eq_s1, LF_RHO, c, t + ZERO_CELSIUS_K):.2g} g/cm3 (ours); the Fig. S1 points scatter 0.0066 g/cm3 (SD) about the fit (ledger note)",
            equation="Landesfeind 2019 SI Eq. S1, rho = p1 + p2 c + p3 T",
            note="Fig. S1 markers lie at 0, 1, 2, 3 M and 10-50 C; 0.5 and 1.5 M are on the linear fit between them")  # fmt: skip

# T2 viscosity -----------------------------------------------------------------------------
lg = v("logan2018a21_eta_ec_emc_3_7")
for i, t in enumerate(lg["T_C"]):
    row("T2", "viscosity", SYSTEM, lg["1.0 m_cP"][i], "mPa s", "logan2018a21_eta_ec_emc_3_7", "measured",
        True, m=1.0, t_c=t, uncertainty="2 % of the measured value (Logan p. A24)",
        note="molality as printed; 1.0 mol/kg is about 1.04 mol/L (Bergstrom 2021 Table I)")  # fmt: skip
    row("T2", "viscosity", "EC:EMC 3:7 w:w (salt-free)", lg["0 m_cP"][i], "mPa s",
        "logan2018a21_eta_ec_emc_3_7", "measured", True, m=0.0, c=0.0, t_c=t,
        uncertainty="2 % of the measured value (Logan p. A24)")  # fmt: skip
bg = v("bergstrom2021_table1_ec_emc_3_7_30C")
for m, cm, (eta, sd) in zip(bg["molality_m"], bg["molarity_M"], bg["eta_mPas"]):
    if m < 0.4:
        continue
    row("T2", "viscosity", SYSTEM, eta, "mPa s", "bergstrom2021_table1_ec_emc_3_7_30C", "measured", False,
        m=m, c=cm, t_c=30, uncertainty=f"+-{sd} mPa s (printed, triplicate)",
        note="secondary: at 1 m 23 % above Logan's 30 C value; the measured eta of this electrolyte scatters by 10-25 % between labs (ledger note)")  # fmt: skip

# T3 conductivity --------------------------------------------------------------------------
for c in C_GRID:
    for t in T_GRID:
        row("T3", "ionic conductivity", SYSTEM, kappa_eq15(LF_KAPPA, c, t + ZERO_CELSIUS_K), "S/m",
            "landesfeind2019_kappa_eq15_ec_emc", "fit", True, c=c, t_c=t,
            uncertainty=f"3 % (error bars of Fig. 8: cell constant, filling, fitting); printed-digit rounding up to +-{rounding(kappa_eq15, LF_KAPPA, c, t + ZERO_CELSIUS_K):.2g} S/m (ours); R2 0.997",
            equation="Landesfeind 2019 Eq. 15",
            note="a measured state point (base concentration and temperature of the grid); the measured value is only in Fig. 8b")  # fmt: skip
for c in C_GRID:
    row("T3", "ionic conductivity", SYSTEM, nyman_kappa_eq22(c), "S/m", "nyman2008_kappa_eq22_ec_emc_25C",
        "fit", False, c=c, t_c=25, uncertainty="A1..A3 with 95 % intervals (Table 2)",
        equation="Nyman 2008 Eq. 22", note="secondary, 25 C, independent lab")  # fmt: skip

# T4 transference number -------------------------------------------------------------------
tp = v("landesfeind2019_tplus_1M_20C_ec_emc")
row("T4", "transference number t+", SYSTEM, tp["measured"], "1", "landesfeind2019_tplus_1M_20C_ec_emc",
    "measured", True, c=1.0, t_c=20, uncertainty="not printed in the text (Figs. 8k and 10b have error bars); the same paper's two fits give 0.22 (Eq. 20, as the text states) and 0.12 (Eq. 22) here",
    note="the text adds 'the fit suggests 0.22' (Eq. 20); Eq. 20 is not evaluable from the printed digits (ledger do_not_evaluate)")  # fmt: skip
for c in C_GRID:
    for t in T_GRID:
        if c != 1.0 and t != 20:
            continue
        if c == 1.0 and t == 20:
            note = "per-temperature fit at the point where the measured value (0.16) is the primary row"
        else:
            note = None
        row("T4", "transference number t+", SYSTEM, quad_eq21_22(LF_T3["tplus_eq22"][str(t)], c), "1",
            "landesfeind2019_table3_eq21_eq22_ec_emc", "fit", False, c=c, t_c=t,
            uncertainty=f"{bounds(LF_T3['tplus_eq22'][str(t)])} (Table III, 90 %); no covariance printed; R2 {LF_T3['tplus_eq22'][str(t)]['R2']}",
            equation="Landesfeind 2019 Eq. 22 with Table III", note=note)  # fmt: skip
row("T4", "transference number t+ (with respect to the EC-EMC mixture)", SYSTEM, nyman_poly("tplus_EC_EMC", 1.0),
    "1", "nyman2008_table3_transport_25C", "fit", False, c=1.0, t_c=25,
    equation="Nyman 2008 Table 3", note="secondary, 25 C")  # fmt: skip

# T5 thermodynamic factor ------------------------------------------------------------------
for c in C_GRID:
    for t in T_GRID:
        if c != 1.0 and t != 20:
            continue
        row("T5", "thermodynamic factor", SYSTEM, quad_eq21_22(LF_T3["TDF_eq21"][str(t)], c), "1",
            "landesfeind2019_table3_eq21_eq22_ec_emc", "fit", t == 20, c=c, t_c=t,
            uncertainty=f"{bounds(LF_T3['TDF_eq21'][str(t)])} (Table III, 90 %); no covariance printed; R2 {LF_T3['TDF_eq21'][str(t)]['R2']}",
            equation="Landesfeind 2019 Eq. 21 with Table III",
            note="the all-temperature fit Eq. 19 of the same data gives 2.07 +- 0.49 (rounding) at 1 M, 20 C, where Eq. 21 gives 1.44, and Nyman 2008 gives 1.99 at 25 C: the reference itself is not known to +-25 %")  # fmt: skip

for c in C_GRID:
    row("T5", "thermodynamic factor", SYSTEM, nyman_tdf(c), "1", "nyman2008_table3_transport_25C", "fit", False,
        c=c, t_c=25, equation="Nyman 2008 Fig. 9 polynomial over 1 - t+ (Table 3)",
        note="secondary, 25 C, independent lab; the sign printed in Table 3 is a misprint (ledger erratum)")  # fmt: skip

# T6 diffusion -----------------------------------------------------------------------------
for c in C_GRID:
    for t in T_GRID:
        if c != 1.0 and t != 20:
            continue
        row("T6", "binary (salt) diffusion coefficient D+-", SYSTEM, dpm_eq18(LF_DPM, c, t + ZERO_CELSIUS_K), "m2/s",
            "landesfeind2019_dpm_eq18_ec_emc", "fit", False, c=c, t_c=t,
            uncertainty=f"{bounds(LF_DPM)} (Table II, 90 %); R2 0.978; separator tortuosity 4.8 +- 0.4 enters",
            equation="Landesfeind 2019 Eq. 18",
            note="NOT self-diffusion: the Fickian salt diffusion coefficient; from MD it needs the Onsager matrix and the TDF, so it is not the plan's T6"
            + ("; the fitted points are at 12 C, not 10 C" if t == 10 else ""))  # fmt: skip
row("T6", "salt diffusion coefficient w.r.t. the thermodynamic driving force D~", SYSTEM,
    nyman_poly("D_tilde_m2_s", 1.0), "m2/s", "nyman2008_table3_transport_25C", "fit", False, c=1.0, t_c=25,
    equation="Nyman 2008 Table 3", note="secondary, 25 C; D~ is not Landesfeind's apparent D+- (Nyman Table 1)")  # fmt: skip
for q in ("self-diffusion D+ (Li+)", "self-diffusion D- (PF6-)", "self-diffusion D of EC in the electrolyte",
          "self-diffusion D of EMC in the electrolyte"):  # fmt: skip
    row("T6", q, SYSTEM, None, "m2/s", None, "gap", True, c=1.0, t_c=20,
        note="no measurement found in ../Lit. Landesfeind 2019 measured none. Candidate, not read: C. Capiglia et al., J. Power Sources 81-82, 859 (1999), 7Li and 19F in EC:EMC 2:8 (Nyman 2008 ref. 4). Nearest read: EC:DMC, 1 mol/kg, 298 K (nmr_uchida2021_diffusion_ec_dmc)")  # fmt: skip
bo = v("borodin2009_table6_ec_dmc_pure")
row("T6", "self-diffusion", "EC (neat)", bo["EC_313K"]["D_exp"] * 1e-10, "m2/s", "borodin2009_table6_ec_dmc_pure",
    "quoted", True, t_c=k_to_c(313.0),
    note="Hayamizu et al. 1999 as quoted by Borodin & Smith 2009 Table 6 (313 K); OPLS&Pol SI Table 13 prints the same source as 0.800e-9")  # fmt: skip
uc = v("nmr_uchida2021_diffusion_ec_dmc")
row("T6", "self-diffusion", "DMC (neat)", uc["solvent"]["D_DMC"][0] * 1e-10, "m2/s", "nmr_uchida2021_diffusion_ec_dmc",
    "measured", True, t_c=k_to_c(uc["temperature_K"]), note="PGSE NMR, x_EC = 0")  # fmt: skip
row("T6", "self-diffusion", "DMC (neat)", bo["DMC_298K"]["D_exp_303K"] * 1e-10, "m2/s",
    "borodin2009_table6_ec_dmc_pure", "quoted", False, t_c=k_to_c(303.0),
    note="Hayamizu et al. 1999 as quoted by Borodin & Smith 2009 (303 K); OPLS&Pol SI Table 13 prints 2.600e-9 without a temperature")  # fmt: skip
row("T6", "self-diffusion", "EMC (neat)", None, "m2/s", None, "gap", True, t_c=25,
    note="no measured value in ../Lit; OPLS&Pol SI Table 13 has none either")  # fmt: skip

# T7 neat solvents -------------------------------------------------------------------------
row("T7", "density", "EC (neat)", bo["EC_313K"]["rho"][1] / 1000.0, "g/cm3", "borodin2009_table6_ec_dmc_pure",
    "quoted", True, t_c=k_to_c(313.0), note="CRC handbook value as quoted by Borodin & Smith (their ref. 74)")  # fmt: skip
ca = v("caleman2012_ec_oplsaa")
row("T7", "density", "EC (neat)", ca["rho_exp"] / 1000.0, "g/cm3", "caleman2012_ec_oplsaa", "quoted", False,
    t_c=k_to_c(312.15), note="DIPPR via the Caleman 2012 SI (not checked against the VoR)")  # fmt: skip
fl = v("density_dmc_emc_ec_fluid2018")
row("T7", "density", "EC (neat)", fl["EC 318.15"][0] / 1000.0, "g/cm3", "density_dmc_emc_ec_fluid2018", "measured",
    False, t_c=k_to_c(318.15), uncertainty=f"+-{fl['EC 318.15'][1] / 1000.0:.2g} g/cm3 (expanded, 95 %)",
    note="NIST ThermoML copy, paper not read")  # fmt: skip
row("T7", "enthalpy of vaporization", "EC (neat)", ca["dhvap_exp"], "kJ/mol", "caleman2012_ec_oplsaa", "quoted",
    True, t_c=k_to_c(312.15), note="DIPPR via the Caleman 2012 SI (not checked against the VoR); the only EC value in the ledger")  # fmt: skip
row("T7", "viscosity", "EC (neat)", bo["EC_313K"]["eta"][1], "mPa s", "borodin2009_table6_ec_dmc_pure", "quoted",
    True, t_c=k_to_c(313.0), note="Hayamizu et al. 1999 as quoted by Borodin & Smith 2009")  # fmt: skip
hq = v("hou2021_quoted_solvent_viscosities")
row("T7", "viscosity", "EC (neat)", hq["EC_313K"], "mPa s", "hou2021_quoted_solvent_viscosities", "quoted", False,
    t_c=k_to_c(313.0), note="secondary quotation (Hou 2021 refs. 73-74)")  # fmt: skip
oh = v("oh2018_table1_emc_density_nd")
row("T7", "density", "EMC (neat)", oh["rho_g_cm3"], "g/cm3", "oh2018_table1_emc_density_nd", "measured", True,
    t_c=k_to_c(oh["T_K"]), uncertainty="u = 6e-5 g/cm3 (standard)",
    note="the only measured EMC density in the ledger; the same paper's DMC is 0.23 % below other sources")  # fmt: skip
row("T7", "enthalpy of vaporization", "EMC (neat)", dh_vap_antoine("goldberg2026_table4_antoine_emc", 298.15), "kJ/mol",
    "goldberg2026_table4_antoine_emc", "derived", True, t_c=25.0,
    uncertainty="none assigned; SC-7 used 40.5 +- 1.0 kJ/mol (docs/design/SC-7-emc-refit.md Q1)",
    equation="ideal-gas Clausius-Clapeyron, dH = R ln10 B T^2/(T+C)^2, from the printed Antoine fit",
    note="no directly measured EMC dH_vap exists in the ledger; the value is ours, not printed")  # fmt: skip
row("T7", "viscosity", "EMC (neat)", lg["EMC_25C_cP"], "mPa s", "logan2018a21_eta_ec_emc_3_7", "quoted", True,
    t_c=25, note="quoted by Logan from Barthel & Gores (1998); Hou 2021 quotes the same 0.65")  # fmt: skip
pe = v("density_dmc_pereiro2004")
zh = v("density_dmc_zhou2010")
for t_k in ("293.15", "298.15", "303.15", "308.15", "313.15"):
    row("T7", "density", "DMC (neat)", pe[t_k][0] / 1000.0, "g/cm3", "density_dmc_pereiro2004", "measured", True,
        t_c=k_to_c(float(t_k)), uncertainty=f"+-{pe[t_k][1] / 1000.0:.2g} g/cm3 (expanded, 95 %)",
        note="NIST ThermoML copy, paper not read; Zhou 2010 agrees within 0.0004 g/cm3")  # fmt: skip
    row("T7", "density", "DMC (neat)", zh[t_k][0] / 1000.0, "g/cm3", "density_dmc_zhou2010", "measured", False,
        t_c=k_to_c(float(t_k)), uncertainty=f"+-{zh[t_k][1] / 1000.0:.2g} g/cm3 (expanded, 95 %)",
        note="NIST ThermoML copy, paper not read")  # fmt: skip
kz = v("kozlova2008_table1_dmc_dhvap")
row("T7", "enthalpy of vaporization", "DMC (neat)", kz["dH_vap_kJ_mol"], "kJ/mol", "kozlova2008_table1_dmc_dhvap",
    "measured", True, t_c=25.0, uncertainty=f"+-{kz['u_kJ_mol']} kJ/mol (printed)")  # fmt: skip
row("T7", "enthalpy of vaporization", "DMC (neat)", dh_vap_antoine("goldberg2026_table4_antoine_dmc", 298.15), "kJ/mol",
    "goldberg2026_table4_antoine_dmc", "derived", False, t_c=25.0,
    equation="ideal-gas Clausius-Clapeyron from the printed Antoine fit", note="the same route as EMC's; 0.64 kJ/mol below Kozlova")  # fmt: skip
row("T7", "viscosity", "DMC (neat)", uc["solvent"]["viscosity"][0], "mPa s", "nmr_uchida2021_diffusion_ec_dmc",
    "measured", True, t_c=k_to_c(uc["temperature_K"]), note="x_EC = 0")  # fmt: skip
row("T7", "viscosity", "DMC (neat)", bo["DMC_298K"]["eta"][1], "mPa s", "borodin2009_table6_ec_dmc_pure", "quoted",
    False, t_c=k_to_c(298.0), note="Hayamizu et al. 1999 as quoted by Borodin & Smith 2009")  # fmt: skip

# T8 dielectric constant -------------------------------------------------------------------
be = v("borodin2009_table6_dielectric")
gr = v("gruber2026_table2_eps_neuhaus")
row("T8", "static dielectric constant", "EC (neat)", be["EC_313K"]["eps_exp"], "1", "borodin2009_table6_dielectric",
    "quoted", True, t_c=k_to_c(313.0), note="secondary quotation; the primary source is not named in Borodin's Table 6")  # fmt: skip
row("T8", "static dielectric constant", "EC (neat)", gr["EC"], "1", "gruber2026_table2_eps_neuhaus", "quoted", False,
    note="Neuhaus et al. 2018 as quoted by Gruber 2026; temperature not printed (liquid EC, above about 36 C)")  # fmt: skip
row("T8", "static dielectric constant", "DMC (neat)", be["DMC_298K"]["eps_exp"], "1", "borodin2009_table6_dielectric",
    "quoted", True, t_c=k_to_c(298.0), note="secondary quotation; the primary source is not named in Borodin's Table 6")  # fmt: skip
row("T8", "static dielectric constant", "DMC (neat)", gr["DMC"], "1", "gruber2026_table2_eps_neuhaus", "quoted",
    False, note="Neuhaus et al. 2018 as quoted by Gruber 2026; temperature not printed")  # fmt: skip
row("T8", "static dielectric constant", "EMC (neat)", None, "1", None, "gap", True, t_c=25,
    note="no source in ../Lit; candidate named in our docs: Hall, Self, Dahn, J. Phys. Chem. C 119, 22322 (2015), doi 10.1021/acs.jpcc.5b06022 (EC/EMC blends, 25-60 C; not read)")  # fmt: skip

# ---------------------------------------------------------------- R0 gate (POL-D4): OPLS&Pol's own numbers

R0 = []
w12 = v("wang2026_si_table12_neat_density")
w13 = v("wang2026_si_table13_neat_self_diffusion")
for sp in ("EC", "EMC", "DMC"):
    exp_rho = w12[sp]["Experiment"]
    exp_d = w13[sp]["Experiment"]
    R0.append(
        {
            "species": sp,
            "T_C_model": None if w12["model_temperature_K"][sp] is None else k_to_c(w12["model_temperature_K"][sp]),
            "density_g_cm3_OPLSPol": w12[sp]["OPLS&Pol"],
            "density_g_cm3_experiment_as_cited": None if exp_rho is None else exp_rho[0],
            "density_experiment_ref": None if exp_rho is None else w12["references"][str(exp_rho[1])],
            "D_m2_s_OPLSPol": sig(w13[sp]["OPLS&Pol"] * 1e-9),
            "D_m2_s_experiment_as_cited": None if exp_d is None else sig(exp_d[0] * 1e-9),
            "D_experiment_ref": None if exp_d is None else w13["references"][str(exp_d[1])],
            "ledger_ids": ["wang2026_si_table12_neat_density", "wang2026_si_table13_neat_self_diffusion"],
        }
    )

GAPS = [
    "T2: eta of EC:EMC 3:7 is known only at 0 and 1.0 mol/kg (Logan, 10-40 C). Landesfeind 2019, which the plan also names, measured no viscosity. Over c there is only Bergstrom 2021 at 30 C, 23 % above Logan at 1 mol/kg: more than the band",
    "T3, T4, T5: Landesfeind's measured points are in figures only; the rows are the printed fits. Publication decision 8 asks for the points",
    "T4: the measured t+ is printed at 1 M, 20 C only (0.16). The same paper's fits give 0.22 (Eq. 20) and 0.12 (Eq. 22) there, a spread as large as the band",
    "T5: Landesfeind's two fits of the same points give 1.44 (Eq. 21) and 2.07 (Eq. 19) at 1 M, 20 C; Nyman 2008 gives 1.99 at 25 C. The spread is larger than the band",
    "T6: no self-diffusion of Li+, PF6-, EC or EMC in LiPF6/EC:EMC 3:7, and none of neat EMC. Landesfeind's D+- is the salt diffusion coefficient, not D+ or D-. Candidate, not read: Capiglia et al., J. Power Sources 81-82, 859 (1999)",
    "T7: EC dH_vap only from DIPPR via the Caleman SI (not checked); EMC dH_vap only derived from vapour pressures; EMC density at 25 C only; DMC densities from ThermoML copies; EC and EMC viscosities only as quotations (Hayamizu 1999 and Barthel & Gores 1998 not read)",
    "T8: no neat EMC dielectric constant. Candidate, not read: Hall, Self, Dahn, J. Phys. Chem. C 119, 22322 (2015). EC and DMC are quotations of unread sources",
    "R0 gate: SI Tables 12-13 print no temperature; SI Figs. 23 and 32 give 298.15 K for EMC and DMC; EC's run temperature is not printed",
]


def build() -> dict:
    return {
        "_about": "Experimental reference values of the measurable set T1-T8 (docs/design/polarizability.md §2), built by build_targets.py from docs/research/summary/literature.json. kind: measured (printed value), fit (printed fit equation evaluated here), derived (ours from printed numbers), gap (no source). primary: the row the scorecard compares with; other rows are secondary checks. Do not edit by hand.",
        "units": {"density": "g/cm3", "viscosity": "mPa s", "conductivity": "S/m", "diffusion": "m2/s",
                  "enthalpy": "kJ/mol", "dimensionless": "1"},
        "bands": BANDS,
        "rows": ROWS,
        "r0_reproduction": R0,
        "gaps": GAPS,
    }


def render() -> str:
    return json.dumps(build(), indent=1, ensure_ascii=False) + "\n"


if __name__ == "__main__":
    text = render()
    if "--check" in sys.argv[1:]:
        if OUT.read_text(encoding="utf-8") != text:
            sys.exit("targets.json is out of date: run build_targets.py")
        print("targets.json is current")
    else:
        OUT.write_text(text, encoding="utf-8")
        print(f"wrote {OUT.name}: {len(ROWS)} rows")
