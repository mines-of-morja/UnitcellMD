"""Size of the two-solvent approximation in Eq. 3 of design A1.5 (review RV-4, ucmd-analysis#1).

The volume-averaged frame has the reference velocity v_VOL = sum_k c_k nu_k v_k over all species
(design A1.5 section 2.1). By Eq. 1 of the note, t+ is linear in the frame weights, so

    exact:  t+^VOL = c_EC nu_EC t+^EC + c_EMC nu_EMC t+^EMC + c_- nu_-
                   = c0 nu0 (phi_EC t+^EC + (1 - phi_EC) t+^EMC) + c_- nu_-
    Eq. 3:  t+^VOL = c0 nu0 t+^SOL + c_- nu_-,   t+^SOL = w_EC t+^EC + (1 - w_EC) t+^EMC

with phi_EC and w_EC the volume and mass fractions of EC within the solvent, c0 nu0 = 1 - c_e nu_e.
The difference is

    delta = exact - Eq. 3 = c0 nu0 (phi_EC - w_EC) (t+^EC - t+^EMC),

zero only for equal partial specific volumes (phi_EC = w_EC) or equal per-solvent t+.

phi_EC needs the partial molar volumes of EC and EMC in the electrolyte, which no ledger entry
gives. Here they are approximated by the pure liquids (ideal mixing): phi_EC = (w/rho_EC) /
(w/rho_EC + (1 - w)/rho_EMC). Every input is read from the literature ledger, from trial T1's
committed result or (one reading, 2026-12-27) from the model's own pure-solvent densities committed
by V-4; temperatures that a ledger entry states only in its text are typed below with the entry
they come from.

Only the density ratio enters phi_EC, so the sensitivity of the coefficient c0 nu0 (phi_EC - w_EC)
to the source of the volumes is d coeff / d ln(rho_EMC / rho_EC) = c0 nu0 phi_EC (1 - phi_EC)
(2026-12-27).

    python3 docs/research/vol-two-solvents/estimate.py [OUT.json]

Stdlib only. Prints a summary; writes the full result as JSON if OUT.json is given.
"""

from __future__ import annotations

import json
import math
import statistics
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
LEDGER = ROOT / "docs/research/summary/literature.json"
T1_RESULT = ROOT / "docs/research/trials/T1/t1_result.json"
# V-4 (studies/2026-11-28_solvent-density-M1): the model's own pure-solvent densities, M1's EC
# (Caleman OPLS-AA, 39 C, 1 fs, studies/2026-11-20_ec-opls-test) and LigParGen EMC (25 C, 0.5 fs,
# SC-1, docs/research/timestep/sc1.json). The pilot is M0, whose EMC is the same LigParGen EMC.
V4_RESULT = ROOT / "docs/research/density-c-T/v4.json"

T_EC_CALEMAN_K = 312.15  # caleman2012_ec_oplsaa, quantity text: "EC at 312.15 K"
T_PILOT_K = 293.15  # T1-tplus-frames.md:8, the pilot at 20 C
W_EC_NOMINAL = 0.3  # EC:EMC 3:7 w:w, T1-tplus-frames.md:8 and Lehnert's mixture
# Fang 2023 (Chem. Sci. 14, 5332), t+^EMC / t+^EC at 1 M, EC:EMC 1:1 v:v, as read in design A1.5.md:45.
# NOT in the ledger, one reading, another composition: used for a scenario only, never as a result.
FANG_RATIO = {"eNMR": (1.24, 0.25), "MD": (1.48, 0.21)}
# T1-tplus-frames.md:25: the production runs "have about 3x smaller errors"
PRODUCTION_SE_FACTOR = 1 / 3
# Molecular formulas (ethylene carbonate C3H4O3, ethyl methyl carbonate C4H8O3); atomic weights
# from the ledger entry iupac_atomic_weights.
FORMULA = {"EC": {"C": 3, "H": 4, "O": 3}, "EMC": {"C": 4, "H": 8, "O": 3}}


def ledger() -> dict:
    return json.loads(LEDGER.read_text())["entries"]


def mean_se(values: list[float]) -> tuple[float, float]:
    """Mean and standard error over blocks (as ucmd_analysis.uncertainty.mean_sem)."""
    return statistics.fmean(values), statistics.stdev(values) / math.sqrt(len(values))


def phi_ideal(w: float, rho_ec: float, rho_emc: float) -> float:
    """Volume fraction of EC within the solvent from the pure-liquid densities (ideal mixing)."""
    v_ec, v_emc = w / rho_ec, (1 - w) / rho_emc
    return v_ec / (v_ec + v_emc)


def density_variants(lit: dict, v4: dict) -> dict:
    """Pure-liquid densities (g/cm3) of EC and EMC: four readings of the ledger and the model's own
    (V-4)."""
    s2 = lit["lehnert2025_si_table_s2_component_densities"]["value"]
    oh = lit["oh2018_table1_emc_density_nd"]["value"]
    fluid = lit["density_dmc_emc_ec_fluid2018"]["value"]
    (fluid_key,) = [k for k in fluid if k.startswith("EC ")]
    t_ec_fluid = float(fluid_key.split()[1])
    rho_ec_fluid = fluid[fluid_key][0] / 1000  # kg/m3 -> g/cm3
    rho_ec_caleman = lit["caleman2012_ec_oplsaa"]["value"]["rho_exp"] / 1000  # g/L -> g/cm3
    slope = (rho_ec_fluid - rho_ec_caleman) / (t_ec_fluid - T_EC_CALEMAN_K)
    rho_ec_20 = rho_ec_caleman + slope * (T_PILOT_K - T_EC_CALEMAN_K)
    emc = oh["rho_g_cm3"]
    emc_src = f"oh2018_table1_emc_density_nd, {oh['T_K']} K"
    return {
        "S2 (RV-4's inputs)": {
            "rho_EC": s2["EC"], "rho_EMC": s2["EMC"],
            "source": "lehnert2025_si_table_s2_component_densities (manufacturer, no T; "
                      "EC ~39 C, EMC 25 C by docs/research/solvent-densities/README.md:13-15)",
        },
        "measured, EC 39 C": {
            "rho_EC": rho_ec_caleman, "rho_EMC": emc,
            "source": f"caleman2012_ec_oplsaa rho_exp ({T_EC_CALEMAN_K} K, DIPPR); {emc_src}",
        },
        "measured, EC 45 C": {
            "rho_EC": rho_ec_fluid, "rho_EMC": emc,
            "source": f"density_dmc_emc_ec_fluid2018 ({t_ec_fluid} K); {emc_src} "
                      "(the pair zeta-ecc.md uses)",
        },
        "EC extrapolated to 20 C": {
            "rho_EC": rho_ec_20, "rho_EMC": emc,
            "source": f"EC linear through the two measured points to {T_PILOT_K} K "
                      f"(supercooled; slope {slope * 1000:.3f} kg/m3/K, my extrapolation); "
                      f"EMC at 25 C ({emc_src}; no 20 C value in the ledger)",
        },
        "model M1, own pure liquids": {
            "rho_EC": v4["ideal_mixing"]["EC_model_39C_1fs"],
            "rho_EMC": v4["ideal_mixing"]["EMC_model_25C_0p5fs"],
            "source": f"{V4_RESULT.relative_to(ROOT)} ideal_mixing: M1 EC 39 C (1 fs), LigParGen "
                      "EMC 25 C (0.5 fs); not a ledger entry, the model's own densities",
        },
    }  # fmt: skip


def molar_mass(lit: dict, formula: dict[str, int]) -> float:
    """g/mol from the ledger's standard atomic weights."""
    weights = lit["iupac_atomic_weights"]["value"]
    return sum(weights[el] * k for el, k in formula.items())


def nyman_stress(lit: dict, w: float, rho_ec: float, rho_emc: float, c0nu0: list[float],
                 diff: list[float]) -> dict:  # fmt: skip
    """Stress case for ideal mixing (review finding D2, 2026-12-27). Nyman 2008 give one partial
    molar volume of the 3:7 solvent in the electrolyte, 87 cm3/mol at 25 C (ledger
    nyman2008_partial_molar_volumes_ec_emc; the ledger notes it is not usable for rho0). Ideal
    mixing of the pure liquids gives more. Where the deficit sits sets phi_EC: on EC alone, on
    EMC alone, or in proportion (which leaves phi_EC as in ideal mixing)."""
    nu0_nyman = lit["nyman2008_partial_molar_volumes_ec_emc"]["value"]["V_solvent_cm3_per_mol"]
    m_ec, m_emc = molar_mass(lit, FORMULA["EC"]), molar_mass(lit, FORMULA["EMC"])
    n_ec, n_emc = w / m_ec, (1 - w) / m_emc
    x_ec = n_ec / (n_ec + n_emc)
    nu_ec, nu_emc = m_ec / rho_ec, m_emc / rho_emc
    nu0_ideal = x_ec * nu_ec + (1 - x_ec) * nu_emc
    deficit = nu0_nyman - nu0_ideal  # per mole of solvent
    cases = {
        "ideal mixing": (nu_ec, nu_emc),
        "deficit on EC only": (nu_ec + deficit / x_ec, nu_emc),
        "deficit on EMC only": (nu_ec, nu_emc + deficit / (1 - x_ec)),
        "deficit in proportion": (nu_ec * nu0_nyman / nu0_ideal, nu_emc * nu0_nyman / nu0_ideal),
    }
    out = {}
    for label, (a, b) in cases.items():
        phi = x_ec * a / (x_ec * a + (1 - x_ec) * b)
        delta = [c0 * (phi - w) * d for c0, d in zip(c0nu0, diff, strict=True)]
        out[label] = {
            "nu_EC_cm3_per_mol": a, "nu_EMC_cm3_per_mol": b, "phi_EC": phi,
            "coefficient_c0nu0_phi_minus_w": statistics.fmean(c0nu0) * (phi - w),
            "delta_mean_se": mean_se(delta),
        }  # fmt: skip
    return {
        "M_EC_g_per_mol": m_ec, "M_EMC_g_per_mol": m_emc, "M0_g_per_mol": 1 / (n_ec + n_emc),
        "x_EC": x_ec, "nu0_ideal_cm3_per_mol": nu0_ideal, "nu0_nyman_cm3_per_mol": nu0_nyman,
        "deficit_cm3_per_mol": deficit, "densities": "measured, EC 39 C", "cases": out,
    }  # fmt: skip


def landesfeind_rho0(lit: dict, t_k: float) -> float:
    """Landesfeind's electrolyte density fit at c = 0 (an extrapolation: the fit covers 0.1-3 M)."""
    p = lit["landesfeind2019_density_fit_ec_emc_3_7"]["value"]
    return p["p1"] + p["p3"] * t_k


def main(out: Path | None) -> dict:
    lit = ledger()
    t1 = json.loads(T1_RESULT.read_text())
    v4 = json.loads(V4_RESULT.read_text())
    b = t1["blocks"]
    nu_e = t1["nu_e_cm3_per_mol"]
    nu_plus = t1["nu_plus_cm3_per_mol"]
    c_e = [x / 1000 for x in b["c_e_mol_per_L"]]  # mol/cm3
    c0nu0 = [1 - ce * nu_e for ce in c_e]
    n = len(b["EC"])

    # The pilot's own EC mass fraction within the solvent, recovered from SOL = w EC + (1 - w) EMC
    w_blocks = [(s - m) / (e - m) for s, e, m in zip(b["SOL"], b["EC"], b["EMC"], strict=True)]
    w = statistics.fmean(w_blocks)
    # Check: T1's VOL (Eq. 3) is Eq. 1 with mass weights, block by block
    for name, nup in nu_plus.items():
        for k in range(n):
            eq1 = c0nu0[k] * (w * b["EC"][k] + (1 - w) * b["EMC"][k]) + c_e[k] * (nu_e - nup)
            assert abs(eq1 - b[f"VOL_{name}"][k]) < 1e-9, (name, k)
    diff = [e - m for e, m in zip(b["EC"], b["EMC"], strict=True)]
    band = t1["a_delta_AB"]["mean"]

    variants = {}
    for label, v in density_variants(lit, v4).items():
        phi = phi_ideal(w, v["rho_EC"], v["rho_EMC"])
        delta = [c0nu0[k] * (phi - w) * diff[k] for k in range(n)]
        exact = {
            name: mean_se([
                c0nu0[k] * (phi * b["EC"][k] + (1 - phi) * b["EMC"][k]) + c_e[k] * (nu_e - nup)
                for k in range(n)
            ])
            for name, nup in nu_plus.items()
        }  # fmt: skip
        coeff = statistics.fmean(c0nu0) * (phi - w)
        variants[label] = {
            **v,
            "phi_EC": phi,
            "phi_minus_w": phi - w,
            "coefficient_c0nu0_phi_minus_w": coeff,
            "delta_per_block": delta,
            "delta_mean_se": mean_se(delta),
            "VOL_exact_mean_se": exact,
            "delta_t_for_band": band / abs(coeff),
            "rho0_ideal_mixing_g_cm3": 1 / (w / v["rho_EC"] + (1 - w) / v["rho_EMC"]),
        }

    # Scenario: Fang's per-solvent ratio with Lehnert's SOL fit at 1 M (not a result)
    sol_fit = lit["lehnert2025_tplus_com_sol_fit_ec_emc"]["value"]["SOL"]
    t_sol_1m = sol_fit["t0"] + sol_fit["t1"] * 1.0
    coeff_ref = variants["measured, EC 39 C"]["coefficient_c0nu0_phi_minus_w"]
    scenario = {}
    for label, (r, dr) in FANG_RATIO.items():
        row = {}
        for tag, ratio in (("low", r - dr), ("central", r), ("high", r + dr)):
            t_ec = t_sol_1m / (W_EC_NOMINAL + (1 - W_EC_NOMINAL) * ratio)
            dt = t_ec * (1 - ratio)
            row[tag] = {"ratio": ratio, "t_EC_minus_t_EMC": dt, "delta": coeff_ref * dt}
        scenario[label] = row

    # Sensitivity to the source of the volumes (2026-12-27): only rho_EMC / rho_EC enters phi_EC
    phi_ref = variants["measured, EC 39 C"]["phi_EC"]
    coeffs = [v["coefficient_c0nu0_phi_minus_w"] for v in variants.values()]
    deltas = [v["delta_mean_se"][0] for v in variants.values()]
    sensitivity = {
        "d_coeff_d_ln_density_ratio": statistics.fmean(c0nu0) * phi_ref * (1 - phi_ref),
        "coefficient_range": [min(coeffs), max(coeffs)],
        "delta_range_on_pilot": [min(deltas), max(deltas)],
        "max_delta_change_on_pilot": max(deltas) - min(deltas),
    }

    ref = variants["measured, EC 39 C"]
    nyman = nyman_stress(lit, w, ref["rho_EC"], ref["rho_EMC"], c0nu0, diff)

    t_room = 298.15
    result = {
        "inputs": {
            "t1_result": str(T1_RESULT.relative_to(ROOT)),
            "v4_result": str(V4_RESULT.relative_to(ROOT)),
            "nu_e_cm3_per_mol": nu_e,
            "nu_plus_cm3_per_mol": nu_plus,
            "c_e_mol_per_L": b["c_e_mol_per_L"],
            "w_EC_recovered_from_T1": w,
            "w_EC_recovered_spread": max(w_blocks) - min(w_blocks),
            "w_EC_nominal": W_EC_NOMINAL,
            "A_B_band": band,
            "t_EC_minus_t_EMC_T1": mean_se(diff),
            "lehnert_sol_fit_1M": t_sol_1m,
        },
        "c0nu0_mean": statistics.fmean(c0nu0),
        "variants": variants,
        "sensitivity_to_volume_source": sensitivity,
        "nyman_stress_case": nyman,
        "landesfeind_rho0_c0_298K": landesfeind_rho0(lit, t_room),
        "landesfeind_rho0_c0_pilot_T": landesfeind_rho0(lit, T_PILOT_K),
        "fang_scenario": scenario,
        "production_projection_delta_se": {
            k: v["delta_mean_se"][1] * PRODUCTION_SE_FACTOR for k, v in variants.items()
        },
    }

    print(f"w_EC (pilot, recovered from T1 SOL) = {w:.5f}; c0 nu0 = {result['c0nu0_mean']:.4f}")
    print(f"t+^EC - t+^EMC (T1) = {mean_se(diff)[0]:.3f} +- {mean_se(diff)[1]:.3f}; "
          f"A/B band = {band:.4f}")  # fmt: skip
    print(f"{'densities':26s} {'rho_EC':>7s} {'rho_EMC':>8s} {'phi_EC':>7s} {'phi-w':>8s} "
          f"{'coeff':>8s} {'delta (mean +- SE)':>20s} {'|dt| for band':>13s}")  # fmt: skip
    for label, v in variants.items():
        d, se = v["delta_mean_se"]
        print(f"{label:26s} {v['rho_EC']:7.4f} {v['rho_EMC']:8.5f} {v['phi_EC']:7.4f} "
              f"{v['phi_minus_w']:+8.4f} {v['coefficient_c0nu0_phi_minus_w']:+8.4f} "
              f"{d:+11.4f} +- {se:.4f} {v['delta_t_for_band']:13.3f}")  # fmt: skip
    print("VOL_A on the pilot: Eq. 3 {:.4f} +- {:.4f}; exact (measured, EC 39 C) {:.4f} +- {:.4f}"
          .format(t1["stats"]["VOL_A"]["mean"], t1["stats"]["VOL_A"]["sem"],
                  *variants["measured, EC 39 C"]["VOL_exact_mean_se"]["A"]))  # fmt: skip
    print(
        f"rho0 at c = 0, 25 C: Landesfeind fit {result['landesfeind_rho0_c0_298K']:.4f}, ideal "
        f"mixing {variants['measured, EC 39 C']['rho0_ideal_mixing_g_cm3']:.4f} g/cm3"
    )
    print(
        f"source of the volumes: d coeff / d ln(rho_EMC/rho_EC) = "
        f"{sensitivity['d_coeff_d_ln_density_ratio']:.4f}; coefficient "
        f"{sensitivity['coefficient_range'][0]:+.4f} .. {sensitivity['coefficient_range'][1]:+.4f}; "
        f"delta on the pilot moves by {sensitivity['max_delta_change_on_pilot']:.4f}"
    )
    print(f"Nyman 2008 solvent volume {nyman['nu0_nyman_cm3_per_mol']} against ideal mixing "
          f"{nyman['nu0_ideal_cm3_per_mol']:.2f} cm3/mol (M0 {nyman['M0_g_per_mol']:.2f} g/mol):")
    for label, case in nyman["cases"].items():
        d, se = case["delta_mean_se"]
        print(f"  {label:22s} phi_EC {case['phi_EC']:.4f}  coeff "
              f"{case['coefficient_c0nu0_phi_minus_w']:+.4f}  delta {d:+.4f} +- {se:.4f}")
    for label, row in scenario.items():
        print(
            f"scenario Fang {label}: delta = {row['central']['delta']:+.4f} "
            f"({row['low']['delta']:+.4f} .. {row['high']['delta']:+.4f})"
        )
    if out is not None:
        out.write_text(json.dumps(result, indent=1) + "\n")
    return result


if __name__ == "__main__":
    main(Path(sys.argv[1]) if len(sys.argv) > 1 else None)
