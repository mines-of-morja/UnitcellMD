"""Control without Drude particles (README §3): do all motions keep the set temperature? python plain_box.py SEED [PS]

216 flexible bent molecules of three atoms with Lennard-Jones forces only, OpenMM's Verlet integrator, `GroupThermostat`
every 10 steps. Prints the temperatures of centres, rotation and internal motion and the drift of the conserved energy.
"""

import sys

import numpy as np
import openmm as mm
from motion import block_mean, temperatures

from groups import KB, GroupThermostat

seed, ps = int(sys.argv[1]), float(sys.argv[2]) if len(sys.argv) > 2 else 200.0
T, DT, EVERY, SIDE, L = 298.15, 0.002, 10, 6, 3.4
rng, system = np.random.default_rng(seed), mm.System()
system.setDefaultPeriodicBoxVectors(*(np.eye(3) * L))
lj, bond, angle = mm.NonbondedForce(), mm.HarmonicBondForce(), mm.HarmonicAngleForce()
lj.setNonbondedMethod(mm.NonbondedForce.CutoffPeriodic)
lj.setCutoffDistance(1.0)
lj.setUseSwitchingFunction(True)
lj.setSwitchingDistance(0.85)
shape, x = np.array([[0.0, 0.0, 0.0], [0.15, 0.0, 0.0], [0.2, 0.14, 0.0]]), []
for i in range(SIDE**3):
    turn = np.linalg.qr(rng.normal(size=(3, 3)))[0]
    x += list(np.array([i % SIDE, i // SIDE % SIDE, i // SIDE**2]) * L / SIDE + (shape - shape.mean(0)) @ turn)
    for _ in range(3):
        system.addParticle(15.0)
        lj.addParticle(0.0, 0.33, 0.9)
    a = 3 * i
    bond.addBond(a, a + 1, 0.15, 2.0e5)
    bond.addBond(a + 1, a + 2, 0.15, 2.0e5)
    angle.addAngle(a, a + 1, a + 2, 1.92, 400.0)
    for p, q in ((a, a + 1), (a + 1, a + 2), (a, a + 2)):
        lj.addException(p, q, 0.0, 1.0, 0.0)
for f in (lj, bond, angle, mm.CMMotionRemover(100)):
    system.addForce(f)
m, mol = np.full(len(x), 15.0), np.repeat(np.arange(SIDE**3), 3)
integ, g = mm.VerletIntegrator(DT), GroupThermostat(m, np.arange(len(x)), mol, T, 0.2)
ctx = mm.Context(system, integ, mm.Platform.getPlatformByName("CPU"), {"Threads": "2"})
ctx.setPositions(np.array(x))
mm.LocalEnergyMinimizer.minimize(ctx, 10.0, 200)
ctx.setVelocitiesToTemperature(T, seed)
rows, n = [], round(ps / DT / EVERY)
for k in range(1, n + 1):
    integ.step(EVERY)
    v = g.apply(np.asarray(ctx.getState(getVelocities=True).getVelocities(asNumpy=True)._value), EVERY * DT)
    ctx.setVelocities(v)
    if k % 5 == 0 and k > n // 2:
        s = ctx.getState(getEnergy=True, getPositions=True)
        t = temperatures(np.asarray(s.getPositions(asNumpy=True)._value), v, m, mol, com_removed=True)
        e = s.getPotentialEnergy()._value + 0.5 * float((m[:, None] * v**2).sum()) + g.energy()
        rows.append([k * EVERY * DT, *t.values(), e])
d = np.array(rows)
text = [f"{name} {b[0]:.2f} ± {b[1]:.2f}" for name, b in zip(t, (block_mean(d[:, j]) for j in range(1, 5)), strict=True)]
slope = np.polyfit(d[:, 0], d[:, 5], 1)[0] / (0.5 * 3 * len(m) * KB) * 1000
print(f"seed {seed}: " + ", ".join(text) + f"; drift {slope:+.2f} K/ns")
