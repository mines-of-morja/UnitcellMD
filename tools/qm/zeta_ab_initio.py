"""ECC scaling factor ζ from ab-initio polarizabilities: trial T5 without experimental input.

Lorentz–Lorenz / Clausius–Mossotti with the polarizabilities of the isolated species:

    (n² − 1)/(n² + 2) = (4π/3) Σ_s N_s α_s

N_s are the species number densities of the MODEL itself: counts per species and the NPT box
volume, both from the MD — no experimental density. α_s are the isotropic mean static
polarizabilities as polarizability volumes (α in bohr³ × 0.14818471 Å³/bohr³, CODATA 2018),
given either as numbers in a.u. (--species NAME:COUNT:ALPHA_AU) or as model files written by
polarizability.py (--model NAME:COUNT:FILE.npz, the isotropic mean of alpha0_au). Then
ε∞ = n² and the ECC charge scaling is ζ = 1/√ε∞ = 1/n (Leontyev & Stuchebrukhov,
Phys. Chem. Chem. Phys. 13, 2613 (2011) [to be ledgered]). This replaces the measured n_D of
trial T5 under the ab-initio decision (ADR 0024, draft).

Limits, stated openly:
- α_s are gas-phase polarizabilities of the isolated species; the condensed-phase electronic
  response differs;
- the Lorentz local field is an approximation for a polar liquid (Onsager's reaction field
  would be the next step);
- Li⁺'s polarizability is tiny against the molecular ones and shifts n invisibly [to be
  ledgered — cite a polarizability table];
- ζ is a mean-field estimate applied uniformly, as in the ECC literature [to be ledgered].

Pure Python, no Psi4. CLI:

    python zeta_ab_initio.py --volume-nm3 12.5 --model EC:60:EC.npz --species PF6:20:42.0
"""

from __future__ import annotations

import argparse
import math
from pathlib import Path

from polarizability import isotropic_mean, read_model

# CODATA 2018: 1 bohr³ in Å³ (bohr radius 5.29177210903e-11 m)
BOHR3_TO_ANGSTROM3 = 0.14818471
ANGSTROM3_PER_NM3 = 1000.0
FOUR_PI_OVER_3 = 4.0 * math.pi / 3.0


def clausius_mossotti_rhs(
    number_density_inv_angstrom3: float, alpha_volume_angstrom3: float
) -> float:
    """(4π/3)·N·α for one species; α as polarizability volume (Å³), N in Å⁻³."""
    return FOUR_PI_OVER_3 * number_density_inv_angstrom3 * alpha_volume_angstrom3


def refractive_index(rhs: float) -> float:
    """n from (n²−1)/(n²+2) = rhs, i.e. n² = (1 + 2·rhs)/(1 − rhs)."""
    if rhs >= 1.0:
        raise ValueError(f"(n²−1)/(n²+2) = {rhs} ≥ 1: no physical refractive index")
    if rhs < 0.0:
        raise ValueError(f"(n²−1)/(n²+2) = {rhs} < 0: no physical refractive index")
    return math.sqrt((1.0 + 2.0 * rhs) / (1.0 - rhs))


def alpha_from_model(path) -> float:
    """Isotropic mean polarizability (bohr³) of a model file written by polarizability.py."""
    return isotropic_mean(read_model(path)["alpha0_au"])


def estimate(species, volume_nm3: float) -> dict:
    """n, ε∞ and ζ for species = [(name, count, alpha_iso_au), ...] in a box of volume_nm3."""
    if volume_nm3 <= 0:
        raise ValueError(f"volume_nm3 must be positive, got {volume_nm3}")
    rows, rhs = [], 0.0
    for name, count, alpha_au in species:
        n_den = int(count) / (volume_nm3 * ANGSTROM3_PER_NM3)
        alpha_vol = float(alpha_au) * BOHR3_TO_ANGSTROM3
        contribution = clausius_mossotti_rhs(n_den, alpha_vol)
        rhs += contribution
        rows.append(
            {
                "species": name,
                "count": int(count),
                "alpha_au": float(alpha_au),
                "number_density_inv_angstrom3": n_den,
                "alpha_volume_angstrom3": alpha_vol,
                "contribution": contribution,
            }
        )
    n = refractive_index(rhs)
    return {"species": rows, "rhs": rhs, "n": n, "eps_inf": n * n, "zeta": 1.0 / n}


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--volume-nm3", type=float, required=True, help="NPT box volume, nm³")
    ap.add_argument(
        "--species",
        action="append",
        default=[],
        metavar="NAME:COUNT:ALPHA_AU",
        help="isotropic alpha in bohr³",
    )
    ap.add_argument(
        "--model",
        action="append",
        default=[],
        metavar="NAME:COUNT:FILE.npz",
        help="isotropic alpha from a polarizability.py model file",
    )
    args = ap.parse_args()
    species = []
    for s in args.species:
        name, count, alpha = s.split(":", 2)
        species.append((name, int(count), float(alpha)))
    for s in args.model:
        name, count, path = s.split(":", 2)
        species.append((name, int(count), alpha_from_model(Path(path))))
    if not species:
        ap.error("at least one --species or --model is required")
    result = estimate(species, args.volume_nm3)
    print(
        f"box volume {args.volume_nm3} nm³; α as polarizability volume "
        f"(1 bohr³ = {BOHR3_TO_ANGSTROM3} Å³, CODATA 2018)"
    )
    print(
        f"{'species':<10} {'count':>6} {'N (1/Å³)':>10} {'α (bohr³)':>10} "
        f"{'α (Å³)':>9} {'(4π/3)Nα':>10}"
    )
    for r in result["species"]:
        print(
            f"{r['species']:<10} {r['count']:>6d} {r['number_density_inv_angstrom3']:>10.5f} "
            f"{r['alpha_au']:>10.3f} {r['alpha_volume_angstrom3']:>9.4f} "
            f"{r['contribution']:>10.6f}"
        )
    print(f"(n²−1)/(n²+2) = {result['rhs']:.6f}")
    print(f"n     = {result['n']:.4f}")
    print(f"ε∞    = {result['eps_inf']:.4f}")
    print(
        f"ζ=1/n = {result['zeta']:.4f}  (ECC charge scaling; Leontyev & Stuchebrukhov, PCCP "
        f"13, 2613 (2011) [to be ledgered])"
    )


if __name__ == "__main__":
    main()
