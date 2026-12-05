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


def ledger_inputs(entries: dict) -> dict:
    """Pull the n_D and density values this calculation uses, with their ledger keys."""
    dmc_keys = ["nD_oh2018_dmc_emc_ec", "nD_comelli2006_dmc_dec_pc", "nD_arbad2006_dmc_dec_pc",
                "nD_kim2010_dmc", "nD_mali2017_dmc"]
    nd_dmc = [entries[k]["value"]["nD"]["DMC"]["298.15"] for k in dmc_keys]
    return {
        "nD_DMC_25C": (nd_dmc, dmc_keys),
        "nD_EMC_25C": (entries["oh2018_table1_emc_density_nd"]["value"]["n_D"],
                       ["oh2018_table1_emc_density_nd"]),
        "nD_EC_318K": (entries["nD_oh2018_dmc_emc_ec"]["value"]["nD"]["EC"]["318.15"],
                       ["nD_oh2018_dmc_emc_ec"]),
        "rho_EC_318K": entries["density_dmc_emc_ec_fluid2018"]["value"]["EC 318.15"][0],
        "rho_EMC_25C": entries["density_dmc_emc_ec_fluid2018"]["value"]["EMC 298.15"][0],
        "rho_DMC_25C": entries["density_dmc_emc_ec_fluid2018"]["value"]["DMC 298.15"][0],
    }


def main() -> None:
    entries = load_entries()
    x = ledger_inputs(entries)
    nd_dmc = sum(x["nD_DMC_25C"][0]) / len(x["nD_DMC_25C"][0])
    nd_emc = x["nD_EMC_25C"][0]
    nd_ec_bound = x["nD_EC_318K"][0]  # n_D falls with T, so this is a lower bound at 25 C
    rho = {"EC": x["rho_EC_318K"], "EMC": x["rho_EMC_25C"], "DMC": x["rho_DMC_25C"]}

    print("Inputs (ledger keys in brackets):")
    print(f"  n_D DMC 25 C  {nd_dmc:.5f}  mean of {len(x['nD_DMC_25C'][0])} sources")
    print(f"  n_D EMC 25 C  {nd_emc:.4f}  [{x['nD_EMC_25C'][1][0]}]")
    print(f"  n_D EC 45 C   {nd_ec_bound:.4f}  [{x['nD_EC_318K'][1][0]}], lower bound at 25 C")
    print(f"  rho EC 45 C   {rho['EC']:.1f} kg/m3; EMC, DMC 25 C {rho['EMC']:.1f}, {rho['DMC']:.1f}")

    phi_ec_emc = volume_fractions({"EC": 0.30, "EMC": 0.70}, rho)
    print("\nEC:EMC 3:7 w:w (volume fractions "
          f"EC {phi_ec_emc['EC']:.3f}, EMC {phi_ec_emc['EMC']:.3f}):")
    for label, n_ec in [("EC n = 45 C value", nd_ec_bound), ("EC n + 0.01", nd_ec_bound + 0.01)]:
        parts = [(n_ec, phi_ec_emc["EC"]), (nd_emc, phi_ec_emc["EMC"])]
        n_lin, n_ll = mix_linear(parts), mix_lorentz_lorenz(parts)
        print(f"  {label:20s} zeta linear {zeta_from_n(n_lin):.4f}   Lorentz-Lorenz {zeta_from_n(n_ll):.4f}")

    phi_3 = {"EC": 0.30, "DMC": 0.35, "EMC": 0.35}  # EC:DMC:EMC 30:35:35 vol %, given by volume
    print("\nEC:DMC:EMC 30:35:35 vol %:")
    for label, n_ec in [("EC n = 45 C value", nd_ec_bound), ("EC n + 0.01", nd_ec_bound + 0.01)]:
        parts = [(n_ec, phi_3["EC"]), (nd_dmc, phi_3["DMC"]), (nd_emc, phi_3["EMC"])]
        n_lin, n_ll = mix_linear(parts), mix_lorentz_lorenz(parts)
        print(f"  {label:20s} zeta linear {zeta_from_n(n_lin):.4f}   Lorentz-Lorenz {zeta_from_n(n_ll):.4f}")

    print("\nPure solvents (25 C, EC at its 45 C bound):")
    for name, n in [("EC", nd_ec_bound), ("EMC", nd_emc), ("DMC", nd_dmc)]:
        print(f"  {name:4s} n {n:.4f}  zeta {zeta_from_n(n):.4f}")

    print(f"\nKirby & Jungwirth 2019 quote eps = 1.78: zeta {zeta_from_n(math.sqrt(1.78)):.4f}")


if __name__ == "__main__":
    main()
