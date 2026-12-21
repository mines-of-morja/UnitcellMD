"""Which kinetic energy does OpenMM's NoseHooverIntegrator hold, and where do the molecule centres then sit? (README §7)

ADR 0020's target T0 - (2/3) dT_half is for a thermostat that holds the on-step kinetic energy, as ucmd's does. This toy
liquid (512 flexible diatomics, made-up parameters) has a fast bond and a long step, so that dT_half is about 5 K, as in
EMC at 1 fs. Printed: T of the molecule centres, of the stored velocities (half-step) and of the on-step velocities.

    tools/oracle/.venv/bin/python <study>/check_thermostat.py --shift-k SHIFT     # target = T0 + SHIFT; about 1 min
"""

from __future__ import annotations

import argparse
import math

import numpy as np
import openmm as mm

K_B = mm.unit.MOLAR_GAS_CONSTANT_R.value_in_unit(mm.unit.kilojoule_per_mole / mm.unit.kelvin)
T0_K = 298.15
N_MOL, MASS_AMU, SPACING_NM, BOND_NM, BOND_K = 512, 6.0, 0.42, 0.109, 43200.0
DT_PS = 0.005


def build(target_k: float, threads: int) -> mm.Context:
    edge = 8 * SPACING_NM
    system = mm.System()
    system.setDefaultPeriodicBoxVectors(mm.Vec3(edge, 0, 0), mm.Vec3(0, edge, 0), mm.Vec3(0, 0, edge))
    nb, bond = mm.NonbondedForce(), mm.HarmonicBondForce()
    nb.setNonbondedMethod(nb.CutoffPeriodic)
    nb.setCutoffDistance(1.0)
    nb.setUseSwitchingFunction(True)
    nb.setSwitchingDistance(0.85)
    rng = np.random.default_rng(5)
    x = []
    for i in range(N_MOL):
        centre = SPACING_NM * np.array([i // 64, i // 8 % 8, i % 8])
        u = rng.normal(size=3)
        x += [centre, centre + BOND_NM * u / np.linalg.norm(u)]
        for sigma, eps in ((0.35, 0.6), (0.24, 0.12)):
            system.addParticle(MASS_AMU)
            nb.addParticle(0.0, sigma, eps)
        nb.addException(2 * i, 2 * i + 1, 0.0, 1.0, 0.0)
        bond.addBond(2 * i, 2 * i + 1, BOND_NM, BOND_K)
    for force in (nb, bond, mm.CMMotionRemover(100)):
        system.addForce(force)
    integrator = mm.NoseHooverIntegrator(target_k, 1.0, DT_PS, 3)
    context = mm.Context(system, integrator, mm.Platform.getPlatformByName("CPU"), {"Threads": str(threads)})
    context.setPositions(x)
    mm.LocalEnergyMinimizer.minimize(context, 10, 200)
    context.setVelocitiesToTemperature(T0_K, 7)
    return context


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--shift-k", type=float, required=True)
    ap.add_argument("--ps", type=float, default=250.0)
    ap.add_argument("--threads", type=int, default=2)
    args = ap.parse_args()
    context = build(T0_K + args.shift_k, args.threads)
    step = context.getIntegrator().step
    step(20000)
    rows = []
    dof, dof_com = 6 * N_MOL - 3, 3 * N_MOL - 3
    for _ in range(round(args.ps / (40 * DT_PS))):
        step(40)
        state = context.getState(getVelocities=True, getForces=True)
        v, f = state.getVelocities(asNumpy=True)._value, state.getForces(asNumpy=True)._value
        p = MASS_AMU * v.reshape(N_MOL, 2, 3).sum(axis=1)
        v_on = v + f * DT_PS / (2 * MASS_AMU)
        rows.append(
            (
                (p * p).sum() / (2 * MASS_AMU * dof_com * K_B),
                MASS_AMU * (v * v).sum() / (dof * K_B),
                MASS_AMU * (v_on * v_on).sum() / (dof * K_B),
                DT_PS**2 * (f * f).sum() / (4 * MASS_AMU * dof * K_B),
            )
        )
    a = np.array(rows)
    se = np.std([b.mean(axis=0) for b in np.array_split(a, 10)], axis=0, ddof=1) / math.sqrt(10)
    print(f"OpenMM {mm.__version__}, target {T0_K + args.shift_k:.2f} K, {args.ps:.0f} ps")
    for name, m, s in zip(("T_com", "T_half-step", "T_on-step", "dT_half"), a.mean(axis=0), se, strict=True):
        print(f"  {name:12s} {m:7.2f} ± {s:.2f} K")


if __name__ == "__main__":
    main()
