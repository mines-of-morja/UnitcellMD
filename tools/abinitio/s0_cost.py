"""AI-2 step S0: GPU cost of the SAPT-FF pair form and of Drude particles, against plain LJ.

    python s0_cost.py PACKAGE.ucsys --platform HIP --steps 3000 --out s0.json

Timing only. No parameter here is a model parameter:
- the pair form A·exp(−B r) − f6(B r)·C6/r⁶ (Tang–Toennies damped, AI-2 §2) gets the exp-6
  equivalent of each atom's existing LJ (α = 12, r_m = 2^(1/6) σ), so the liquid stays stable;
- Drude particles (placeholder α = 1 Å³ on every atom heavier than Li, k_D = 1000 kcal mol⁻¹ Å⁻²,
  Drude mass 0.4 amu, hard wall 0.02 nm) only make the cost of the extra particles, the Drude
  force and the dual thermostat visible.

Variants: lj (the oracle's system), saptff, lj+drude, saptff+drude. Same package, cutoff 1.4 nm,
PME tolerance 1e-5, 1 fs, 293.15 K, Langevin 1/ps (Drude: DrudeLangevinIntegrator, 1 K, 20/ps).
Prints and writes ns/day per variant and whether the energies stayed finite.
"""

from __future__ import annotations

import argparse
import json
import math
import sys
import time
from pathlib import Path

import numpy as np
import openmm as mm

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "oracle"))
from oracle import load_topology, molecular_system

CUTOFF_NM = 1.4
EWALD_TOL = 1e-5
T_K = 293.15
DT_PS = 0.001
ALPHA_EXP6 = 12.0
# Drude placeholders (timing only): 1 Å³ in nm³; k_D = 1000 kcal/mol/Å² in kJ/mol/nm²
ALPHA_DRUDE_NM3 = 1.0e-3
K_DRUDE = 1000.0 * 4.184 * 100.0
COULOMB_KJMOL_NM = 138.935457644  # ONE_4PI_EPS0 of OpenMM's unit system, for q_D only
DRUDE_MASS = 0.4
GROUP_LJ, GROUP_LJ14 = 6, 7

SAPTFF = (
    "A*exp(-B*r) - f6*C6/r^6;"
    "f6 = 1 - exp(-x)*(1 + x + x^2/2 + x^3/6 + x^4/24 + x^5/120 + x^6/720); x = B*r;"
    "A = sqrt(A1*A2); B = 0.5*(B1+B2); C6 = sqrt(C61*C62)"
)


def exp6_from_lj(sigma_nm: float, eps_kjmol: float) -> tuple[float, float, float]:
    """(A kJ/mol, B 1/nm, C6 kJ/mol nm⁶) of the exp-6 potential with the LJ's minimum (r_m, −ε)
    and steepness α: A = 6ε e^α/(α−6), B = α/r_m, C6 = α ε r_m⁶/(α−6)."""
    if eps_kjmol <= 0.0 or sigma_nm <= 0.0:
        return 0.0, 1.0 / max(sigma_nm, 0.1), 0.0
    r_m = 2.0 ** (1.0 / 6.0) * sigma_nm
    a = ALPHA_EXP6
    return 6.0 * eps_kjmol * math.exp(a) / (a - 6.0), a / r_m, a * eps_kjmol * r_m**6 / (a - 6.0)


def replace_lj_with_saptff(system: mm.System, top) -> None:
    """Remove the oracle's LJ forces (groups 6 and 7) and add the damped exp-6 form in their place.
    1-4 pairs are left out (timing of the non-bonded kernel only)."""
    for k in reversed(range(system.getNumForces())):
        if system.getForce(k).getForceGroup() in (GROUP_LJ, GROUP_LJ14):
            system.removeForce(k)
    f = mm.CustomNonbondedForce(SAPTFF)
    for name in ("A", "B", "C6"):
        f.addPerParticleParameter(name)
    for s, e in zip(top.sigma_nm, top.epsilon_kjmol, strict=True):
        f.addParticle(list(exp6_from_lj(float(s), float(e))))
    for i, j in (*top.excluded, *top.pairs14):
        f.addExclusion(i, j)
    f.setNonbondedMethod(mm.CustomNonbondedForce.CutoffPeriodic)
    f.setCutoffDistance(CUTOFF_NM)
    f.setUseLongRangeCorrection(True)
    f.setForceGroup(GROUP_LJ)
    system.addForce(f)


def add_drude(system: mm.System, top, positions: np.ndarray) -> tuple[np.ndarray, int]:
    """One Drude particle per atom heavier than Li (mass > 7.5 amu); returns the positions with
    the Drude particles appended, and their number. A Drude particle is excluded from its parent,
    from its parent's excluded and 1-4 partners, and from those partners' Drude particles; Drude
    pairs whose parents are excluded partners get Thole screening."""
    forces = [system.getForce(k) for k in range(system.getNumForces())]
    coulomb = next(f for f in forces if isinstance(f, mm.NonbondedForce))
    customs = [f for f in forces if isinstance(f, mm.CustomNonbondedForce)]
    drude = mm.DrudeForce()
    q_d = -math.sqrt(ALPHA_DRUDE_NM3 * K_DRUDE / COULOMB_KJMOL_NM)
    partners: dict[int, set[int]] = {}
    for i, j in (*top.excluded, *top.pairs14):
        partners.setdefault(i, set()).add(j)
        partners.setdefault(j, set()).add(i)
    drude_of: dict[int, int] = {}  # parent atom -> Drude particle index
    slot_of: dict[int, int] = {}  # parent atom -> index within DrudeForce
    extra = []
    for i, mass in enumerate(top.masses_amu):
        if mass <= 7.5:
            continue
        system.setParticleMass(i, float(mass) - DRUDE_MASS)
        d = system.addParticle(DRUDE_MASS)
        q, s, e = coulomb.getParticleParameters(i)
        coulomb.setParticleParameters(i, q._value - q_d, s, e)
        coulomb.addParticle(q_d, 1.0, 0.0)
        for f in customs:
            f.addParticle([0.0] * f.getNumPerParticleParameters())
        slot_of[i] = drude.addParticle(d, i, -1, -1, -1, q_d, ALPHA_DRUDE_NM3, 1.0, 1.0)
        drude_of[i] = d
        extra.append(positions[i] + 1e-4)
    pairs: set[tuple[int, int]] = set()
    screened: set[tuple[int, int]] = set()
    for i, d in drude_of.items():
        pairs.add((i, d))
        for j in partners.get(i, ()):
            pairs.add(tuple(sorted((d, j))))
            if j in drude_of:
                pairs.add(tuple(sorted((d, drude_of[j]))))
                screened.add(tuple(sorted((slot_of[i], slot_of[j]))))
    for a, b in sorted(pairs):
        coulomb.addException(a, b, 0.0, 1.0, 0.0, True)
        for f in customs:
            f.addExclusion(a, b)
    for a, b in sorted(screened):
        drude.addScreenedPair(a, b, 2.6)
    system.addForce(drude)
    return np.vstack([positions, np.array(extra)]), len(drude_of)


def time_variant(name: str, pkg: Path, platform: str, steps: int) -> dict:
    top = load_topology(pkg)
    positions = np.asarray(top.positions_nm, dtype=float)
    system = molecular_system(top, cutoff_nm=CUTOFF_NM, ewald_tolerance=EWALD_TOL)
    if "saptff" in name:
        replace_lj_with_saptff(system, top)
    n_drude = 0
    if "drude" in name:
        positions, n_drude = add_drude(system, top, positions)
        integ = mm.DrudeLangevinIntegrator(T_K, 1.0, 1.0, 20.0, DT_PS)
        integ.setMaxDrudeDistance(0.02)
    else:
        integ = mm.LangevinMiddleIntegrator(T_K, 1.0, DT_PS)
    props = {"Precision": "mixed"} if platform in ("HIP", "OpenCL", "CUDA") else {}
    ctx = mm.Context(system, integ, mm.Platform.getPlatformByName(platform), props)
    ctx.setPositions(positions)
    ctx.setVelocitiesToTemperature(T_K, 20261205)
    integ.step(min(200, steps))  # warm-up: kernels compiled, neighbour lists built
    ctx.getState(getEnergy=True)
    t0 = time.perf_counter()
    integ.step(steps)
    e = ctx.getState(getEnergy=True).getPotentialEnergy()._value
    wall = time.perf_counter() - t0
    return {"variant": name, "steps": steps, "wall_s": round(wall, 2),
            "ns_per_day": round(steps * DT_PS * 1e-3 / wall * 86400.0, 2),
            "n_particles": system.getNumParticles(), "n_drude": n_drude,
            "final_potential_kjmol": e, "finite": bool(math.isfinite(e))}  # fmt: skip


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("package", type=Path)
    ap.add_argument("--platform", default="HIP")
    ap.add_argument("--steps", type=int, default=3000)
    ap.add_argument("--variants", nargs="+", default=["lj", "saptff", "lj+drude", "saptff+drude"])
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()
    rows = []
    for v in args.variants:
        rows.append(time_variant(v, args.package, args.platform, args.steps))
        print(json.dumps(rows[-1]), flush=True)
    base = next((r["ns_per_day"] for r in rows if r["variant"] == "lj"), None)
    for r in rows:
        r["cost_vs_lj"] = round(base / r["ns_per_day"], 2) if base else None
    meta = {"package": str(args.package), "platform": args.platform, "openmm": mm.__version__}
    args.out.write_text(json.dumps({"meta": meta, "rows": rows}, indent=1) + "\n")


if __name__ == "__main__":
    main()
