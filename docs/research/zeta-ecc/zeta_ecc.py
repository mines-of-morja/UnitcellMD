"""zeta_ECC from the refractive indices in the literature ledger (strategy M3, issue #27).

ECC (Leontyev & Stuchebrukhov 2011; Kirby & Jungwirth 2019): zeta = 1/sqrt(eps_el), with
eps_el = n^2 of the solvent mixture. Every input is read from docs/research/summary/literature.json;
nothing is typed in here except the choice of which ledger entries to use. Stdlib only.

Run from the repository root:  python3 docs/research/zeta-ecc/zeta_ecc.py
"""

from __future__ import annotations

import json
import math
from pathlib import Path

LEDGER = Path(__file__).resolve().parents[1] / "summary" / "literature.json"

# Units: n dimensionless, rho in kg/m3, M in g/mol, mass fractions in w:w, volume fractions in vol %.


def load_entries(path: Path = LEDGER) -> dict:
    with path.open(encoding="utf-8") as f:
        return json.load(f)["entries"]


def lorentz_lorenz(n: float) -> float:
    """(n^2 - 1)/(n^2 + 2): additive over volume fractions in the Lorentz-Lorenz mixing rule."""
    return (n * n - 1.0) / (n * n + 2.0)


def zeta_from_n(n: float) -> float:
    """ECC: zeta = 1/sqrt(eps_el), eps_el = n^2."""
    return 1.0 / math.sqrt(n * n)


def mix_linear(parts: list[tuple[float, float]]) -> float:
    """eps_mix = sum(phi_i * n_i^2) for (n_i, phi_i); returns n_mix."""
    return math.sqrt(sum(phi * n * n for n, phi in parts))


def mix_lorentz_lorenz(parts: list[tuple[float, float]]) -> float:
    """Volume-fraction Lorentz-Lorenz mixing for (n_i, phi_i); returns n_mix."""
    s = sum(phi * lorentz_lorenz(n) for n, phi in parts)
    return math.sqrt((1.0 + 2.0 * s) / (1.0 - s))


def volume_fractions(mass_fractions: dict[str, float], rho: dict[str, float]) -> dict[str, float]:
    """Volume fractions from mass fractions and densities (ideal mixing, salt neglected)."""
    v = {k: mass_fractions[k] / rho[k] for k in mass_fractions}
    total = sum(v.values())
    return {k: x / total for k, x in v.items()}


def dn_dT_from_ledger(entries: dict) -> float:
    """Temperature slope of n_D (per K) from the DMC pair in the Comelli 2006 record (298.15 and 308.15 K).

    Used only to move the EC index from 45 C to 25 C. Pure EC melts near 36 C, so its 25 C index
    is supercooled and not measured; the slope is taken from DMC and assumed the same for EC.
    """
    nd = entries["nD_comelli2006_dmc_dec_pc"]["value"]["nD"]["DMC"]
    return (nd["308.15"] - nd["298.15"]) / (308.15 - 298.15)


# Temperatures of the Gruber campaign (docs/design/gruber-campaign.md section 5), in degC.
GRUBER_TEMPERATURES_C = (-20.0, -5.0, 10.0, 25.0, 45.0)


def slope_range_from_ledger(entries: dict) -> tuple[float, float]:
    """Smallest and largest dn/dT (per K) of the carbonate pairs in the Comelli 2006 and 2010 records.

    DMC, DEC and PC, each as the two-point slope of its record. These are the only n_D(T) pairs in
    the ledger for carbonates; EMC and EC have none. Used only as the spread of an assumed slope.
    """
    pairs = [
        ("nD_comelli2006_dmc_dec_pc", "298.15", "308.15"),
        ("nD_comelli2010_dmc_dec_pc", "293.15", "313.15"),
    ]
    slopes = []
    for key, t1, t2 in pairs:
        for nd in entries[key]["value"]["nD"].values():
            slopes.append((nd[t2] - nd[t1]) / (float(t2) - float(t1)))
    return min(slopes), max(slopes)


def zeta_gruber_solvent(
    nd_ec_45: float, nd_dmc_25: float, nd_emc_25: float, t_c: float, slope: float
) -> float:
    """zeta_ECC (Lorentz-Lorenz) of EC:DMC:EMC 30:35:35 vol % at t_c degC, an estimate.

    Every index is moved linearly from its ledger temperature (EC 45 C, DMC and EMC 25 C) with one
    assumed slope (per K). The volume fractions are held at 30:35:35; salt and VC are left out.
    """
    parts = [
        (nd_ec_45 + slope * (t_c - 45.0), 0.30),
        (nd_dmc_25 + slope * (t_c - 25.0), 0.35),
        (nd_emc_25 + slope * (t_c - 25.0), 0.35),
    ]
    return zeta_from_n(mix_lorentz_lorenz(parts))


def ledger_inputs(entries: dict) -> dict:
    """Pull the n_D and density values this calculation uses, with their ledger keys."""
    dmc_keys = [
        "nD_oh2018_dmc_emc_ec",
        "nD_comelli2006_dmc_dec_pc",
        "nD_arbad2006_dmc_dec_pc",
        "nD_kim2010_dmc",
        "nD_mali2017_dmc",
    ]
    nd_dmc = [entries[k]["value"]["nD"]["DMC"]["298.15"] for k in dmc_keys]
    return {
        "nD_DMC_25C": (nd_dmc, dmc_keys),
        "nD_EMC_25C": (
            entries["oh2018_table1_emc_density_nd"]["value"]["n_D"],
            ["oh2018_table1_emc_density_nd"],
        ),
        "nD_EC_318K": (
            entries["nD_oh2018_dmc_emc_ec"]["value"]["nD"]["EC"]["318.15"],
            ["nD_oh2018_dmc_emc_ec"],
        ),
        "rho_EC_318K": entries["density_dmc_emc_ec_fluid2018"]["value"]["EC 318.15"][0],
        "rho_EMC_25C": entries["density_dmc_emc_ec_fluid2018"]["value"]["EMC 298.15"][0],
        "rho_DMC_25C": entries["density_dmc_emc_ec_fluid2018"]["value"]["DMC 298.15"][0],
    }


def main() -> None:
    entries = load_entries()
    x = ledger_inputs(entries)
    nd_dmc = sum(x["nD_DMC_25C"][0]) / len(x["nD_DMC_25C"][0])
    nd_emc = x["nD_EMC_25C"][0]
    nd_ec_45 = x["nD_EC_318K"][0]
    slope = dn_dT_from_ledger(entries)
    # EC at 25 C is supercooled (melts near 36 C): estimate from the 45 C value and the DMC slope.
    nd_ec_25 = nd_ec_45 + (318.15 - 298.15) * (-slope)
    rho = {"EC": x["rho_EC_318K"], "EMC": x["rho_EMC_25C"], "DMC": x["rho_DMC_25C"]}

    print("Inputs (ledger keys in brackets):")
    print(f"  n_D DMC 25 C  {nd_dmc:.5f}  mean of {len(x['nD_DMC_25C'][0])} sources")
    print(f"  n_D EMC 25 C  {nd_emc:.4f}  [{x['nD_EMC_25C'][1][0]}]")
    print(f"  n_D EC 45 C   {nd_ec_45:.4f}  [{x['nD_EC_318K'][1][0]}]")
    print(
        f"  dn/dT         {slope * 1e4:.2f} e-4 per K  [nD_comelli2006_dmc_dec_pc, DMC, assumed for EC]"
    )
    print(
        f"  n_D EC 25 C   {nd_ec_25:.4f}  estimate: 45 C value + 20 K x slope (supercooled, not measured)"
    )
    print(
        f"  rho EC 45 C   {rho['EC']:.1f} kg/m3; EMC, DMC 25 C {rho['EMC']:.1f}, {rho['DMC']:.1f}"
    )

    phi_ec_emc = volume_fractions({"EC": 0.30, "EMC": 0.70}, rho)
    print(
        "\nEC:EMC 3:7 w:w (volume fractions "
        f"EC {phi_ec_emc['EC']:.3f}, EMC {phi_ec_emc['EMC']:.3f}), EC index at 25 C:"
    )
    parts = [(nd_ec_25, phi_ec_emc["EC"]), (nd_emc, phi_ec_emc["EMC"])]
    n_lin, n_ll = mix_linear(parts), mix_lorentz_lorenz(parts)
    print(f"  zeta Lorentz-Lorenz {zeta_from_n(n_ll):.4f}   linear n^2 {zeta_from_n(n_lin):.4f}")
    print(
        f"  sensitivity, EC index -0.01 / +0.01: "
        f"{zeta_from_n(mix_lorentz_lorenz([(nd_ec_25 - 0.01, phi_ec_emc['EC']), (nd_emc, phi_ec_emc['EMC'])])):.4f} / "
        f"{zeta_from_n(mix_lorentz_lorenz([(nd_ec_25 + 0.01, phi_ec_emc['EC']), (nd_emc, phi_ec_emc['EMC'])])):.4f}"
    )

    phi_3 = {"EC": 0.30, "DMC": 0.35, "EMC": 0.35}  # EC:DMC:EMC 30:35:35 vol %, given by volume
    parts3 = [(nd_ec_25, phi_3["EC"]), (nd_dmc, phi_3["DMC"]), (nd_emc, phi_3["EMC"])]
    n3_lin, n3_ll = mix_linear(parts3), mix_lorentz_lorenz(parts3)
    print("\nEC:DMC:EMC 30:35:35 vol %:")
    print(f"  zeta Lorentz-Lorenz {zeta_from_n(n3_ll):.4f}   linear n^2 {zeta_from_n(n3_lin):.4f}")

    lo, hi = slope_range_from_ledger(entries)
    print(
        "\nEC:DMC:EMC 30:35:35 vol % at the Gruber campaign temperatures (ESTIMATE: EMC and EC have no"
        "\n  n_D(T) in the ledger; one slope for all three, the DMC slope, in brackets the carbonate"
        f"\n  spread {lo * 1e4:.1f} to {hi * 1e4:.1f} e-4 per K; volume fractions fixed; salt and VC left out):"
    )
    for t_c in GRUBER_TEMPERATURES_C:
        z_mid = zeta_gruber_solvent(nd_ec_45, nd_dmc, nd_emc, t_c, slope)
        z_a = zeta_gruber_solvent(nd_ec_45, nd_dmc, nd_emc, t_c, lo)
        z_b = zeta_gruber_solvent(nd_ec_45, nd_dmc, nd_emc, t_c, hi)
        print(f"  {t_c:5.0f} C  zeta {z_mid:.4f}  [{min(z_a, z_b):.4f} .. {max(z_a, z_b):.4f}]")

    print("\nPure solvents (25 C; EC index estimated as above):")
    for name, n in [("EC", nd_ec_25), ("EMC", nd_emc), ("DMC", nd_dmc)]:
        print(f"  {name:4s} n {n:.4f}  zeta {zeta_from_n(n):.4f}")

    print(f"\nKirby & Jungwirth 2019 quote eps = 1.78: zeta {zeta_from_n(math.sqrt(1.78)):.4f}")


if __name__ == "__main__":
    main()
