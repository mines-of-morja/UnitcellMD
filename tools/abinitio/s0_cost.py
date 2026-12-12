"""AI-2 step S0: GPU cost of the SAPT-FF pair form and of Drude particles, against plain LJ.

    python s0_cost.py PACKAGE.ucsys --platform HIP --steps 3000 --out s0.json

Timing only. No parameter here is a model parameter:
- the pair form is Eq. 19 of Van Vleet, Misquitta, Schmidt 2018 (AI-2 §2: four P·exp terms, C6-C12
  with Tang–Toennies damping, geometric rules), added as an extra kernel with zero prefactors: full
  evaluation cost, no force. The dynamics stay those of the LJ model. Variant lj2 (the LJ kernel
  split in two halves) measures what one extra kernel costs, which is subtracted (`derived`);
- Drude particles (placeholder α = 1 Å³ on every atom heavier than Li, k_D = 1000 kcal mol⁻¹ Å⁻²,
  Drude mass 0.4 amu, hard wall 0.02 nm) only make the cost of the extra particles, the Drude
  force and the dual thermostat visible.

Variants: lj (the oracle's system), lj2, lj+saptff, lj+drude, lj+saptff+drude; "-ig" restricts the
custom pair kernels of a Drude variant to the real atoms (interaction groups). Same package, cutoff 1.4 nm,
PME tolerance 1e-5, 1 fs, 293.15 K, Langevin 1/ps (Drude: DrudeLangevinIntegrator, 1 K, 20/ps).
Prints and writes ns/day per variant and whether the energies stayed finite.
"""

from __future__ import annotations

import argparse
import copy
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


def _f2n(n2: int) -> str:
    """Tang–Toennies damping f_2n(x) as an OpenMM expression."""
    terms = " + ".join(f"x^{k}/{math.factorial(k)}" for k in range(1, n2 + 1))
    return f"(1 - exp(-x)*(1 + {terms}))"


# Eq. 19 of Van Vleet, Misquitta, Schmidt, JCTC 14, 739 (2018), isotropic, short-range terms summed
# (they share B_ij and P): the cost of the real expression, with timing-only values (see main docstring)
SAPTFF = (
    "(Aex1*Aex2 - Ael1*Ael2 - Ain1*Ain2 - Ahf1*Ahf2)*P*exp(-Bij*r)"
    f" - {_f2n(6)}*sqrt(C61*C62)/r^6 - {_f2n(8)}*sqrt(C81*C82)/r^8"
    f" - {_f2n(10)}*sqrt(C101*C102)/r^10 - {_f2n(12)}*sqrt(C121*C122)/r^12;"
    "x = Bij*r - (2*Bij^2*r + 3*Bij)*r/(Bij^2*r^2 + 3*Bij*r + 3);"
    "P = (Bij*r)^2/3 + Bij*r + 1; Bij = sqrt(B1*B2)"
)
PARAMS = ("Aex", "Ael", "Ain", "Ahf", "B", "C6", "C8", "C10", "C12")


def exp6_from_lj(sigma_nm: float, eps_kjmol: float) -> tuple[float, float, float]:
    """(A kJ/mol, B 1/nm, C6 kJ/mol nm⁶) of the exp-6 potential with the LJ's minimum (r_m, −ε)
    and steepness α: A = 6ε e^α/(α−6), B = α/r_m, C6 = α ε r_m⁶/(α−6)."""
    if eps_kjmol <= 0.0 or sigma_nm <= 0.0:
        return 0.0, 1.0 / max(sigma_nm, 0.1), 0.0
    r_m = 2.0 ** (1.0 / 6.0) * sigma_nm
    a = ALPHA_EXP6
    return 6.0 * eps_kjmol * math.exp(a) / (a - 6.0), a / r_m, a * eps_kjmol * r_m**6 / (a - 6.0)


def lj_force(system: mm.System) -> mm.CustomNonbondedForce:
    return next(
        system.getForce(k)
        for k in range(system.getNumForces())
        if system.getForce(k).getForceGroup() == GROUP_LJ
    )


def split_lj(system: mm.System) -> None:
    """The LJ kernel twice at half strength each: same physics, one more kernel. The cost of one
    custom kernel is then t(lj2) − t(lj)."""
    lj = lj_force(system)
    main, defs = lj.getEnergyFunction().split(";", 1)
    lj.setEnergyFunction(f"0.5*({main});{defs}")
    system.addForce(copy.deepcopy(lj))


def add_saptff_zero(system: mm.System, top) -> None:
    """Eq. 19 as an extra kernel with all prefactors zero: it costs the full evaluation and changes
    no force, so the dynamics stay those of the LJ model (a bounded P·exp wall with placeholder
    values lets Li⁺ collapse onto a carbonyl O, which a timing run must not depend on). B is the
    exp-6 value of each atom's LJ, so exp() sees realistic arguments."""
    lj = lj_force(system)
    f = mm.CustomNonbondedForce(SAPTFF)
    for name in PARAMS:
        f.addPerParticleParameter(name)
    for sig, eps in zip(top.sigma_nm, top.epsilon_kjmol, strict=True):
        b = exp6_from_lj(float(sig), float(eps))[1]
        f.addParticle([0.0, 0.0, 0.0, 0.0, b, 0.0, 0.0, 0.0, 0.0])
    for k in range(lj.getNumExclusions()):
        f.addExclusion(*lj.getExclusionParticles(k))
    f.setNonbondedMethod(mm.CustomNonbondedForce.CutoffPeriodic)
    f.setCutoffDistance(CUTOFF_NM)
    # OpenMM's numerical long-range correction does not converge for this expression; it is a
    # one-off at context creation, not part of the per-step cost. Production: analytic C_2n tail.
    f.setUseLongRangeCorrection(False)
    f.setForceGroup(GROUP_LJ + 10)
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
    if name == "lj2":
        split_lj(system)
    if "saptff" in name:
        add_saptff_zero(system, top)
    n_drude = 0
    if "drude" in name:
        n_real = system.getNumParticles()
        positions, n_drude = add_drude(system, top, positions)
        if name.endswith("-ig"):  # pair kernels over the real atoms only (Drude params are zero)
            real = range(n_real)
            for k in range(system.getNumForces()):
                f = system.getForce(k)
                if isinstance(f, mm.CustomNonbondedForce):
                    f.addInteractionGroup(real, real)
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
    ap.add_argument(
        "--variants", nargs="+", default=["lj", "lj2", "lj+saptff", "lj+drude", "lj+saptff+drude"]
    )
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()
    rows = []
    for v in args.variants:
        rows.append(time_variant(v, args.package, args.platform, args.steps))
        print(json.dumps(rows[-1]), flush=True)
    t = {r["variant"]: r["wall_s"] / r["steps"] for r in rows}
    for r in rows:
        r["cost_vs_lj"] = round(t[r["variant"]] / t["lj"], 3) if "lj" in t else None
    derived = {}
    if {"lj", "lj2"} <= t.keys():
        kernel = t["lj2"] - t["lj"]  # one LJ custom kernel
        derived["lj_kernel_share"] = round(kernel / t["lj"], 3)
        for v in ("lj+saptff", "lj+saptff+drude", "lj+saptff+drude-ig"):
            if v in t:  # the SAPT-FF kernel replaces the LJ kernel in the real model
                derived[v.replace("lj+", "") + "_cost_vs_lj"] = round((t[v] - kernel) / t["lj"], 3)
        for v in ("lj+drude", "lj+drude-ig"):
            if v in t:
                derived[v + "_cost_vs_lj"] = round(t[v] / t["lj"], 3)
    print(json.dumps(derived), flush=True)
    meta = {"package": str(args.package), "platform": args.platform, "openmm": mm.__version__}
    args.out.write_text(
        json.dumps({"meta": meta, "rows": rows, "derived": derived}, indent=1) + "\n"
    )


if __name__ == "__main__":
    main()
