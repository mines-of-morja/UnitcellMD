"""How warm does a vibration get at 1 fs? Harmonic oscillators of one frequency at 298.15 K (README §6), inside the HIP image.

Prints m<v²>/kT and k<x²>/kT for OpenMM's DrudeLangevinIntegrator and LangevinMiddleIntegrator; 1 is right.
"""

import numpy as np
import openmm as mm

KB, T, N, DT, M = 0.00831446261815324, 298.15, 4000, 0.001, 1.0
MAKE = {
    "DrudeLangevin": lambda: mm.DrudeLangevinIntegrator(T, 5.0, 1.0, 20.0, DT),
    "LangevinMiddle": lambda: mm.LangevinMiddleIntegrator(T, 5.0, DT),
}
for name, make in MAKE.items():
    for cm in (300, 1000, 1800, 3000):
        w = cm * 0.18836516  # rad/ps
        system = mm.System()
        spring = mm.CustomExternalForce(f"0.5*{M * w * w}*(x*x+y*y+z*z)")
        for i in range(N):
            system.addParticle(M)
            spring.addParticle(i, [])
        system.addForce(spring)
        if name == "DrudeLangevin":
            system.addForce(mm.DrudeForce())  # the integrator asks for one; it holds no pair
        integ = make()
        integ.setRandomNumberSeed(1)
        ctx = mm.Context(system, integ, mm.Platform.getPlatformByName("Reference"))
        rng, sd = np.random.default_rng(2), np.sqrt(KB * T / M)
        ctx.setPositions(rng.normal(size=(N, 3)) * sd / w)
        ctx.setVelocities(rng.normal(size=(N, 3)) * sd)
        integ.step(1000)
        r = []
        for _ in range(120):
            integ.step(37)
            s = ctx.getState(getPositions=True, getVelocities=True)
            v, x = s.getVelocities(asNumpy=True)._value, s.getPositions(asNumpy=True)._value
            r.append([M * (v**2).mean() / (KB * T), M * w * w * (x**2).mean() / (KB * T)])
        v2, x2 = np.mean(r, axis=0)
        print(f"{name:15s} {cm:5d} cm-1: velocity {v2:.4f}, position {x2:.4f}, 1/(1-(w dt/2)^2) = {1 / (1 - (w * DT / 2) ** 2):.4f}")
