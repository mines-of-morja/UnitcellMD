"""Predicted internal temperature of the Langevin run from EMC's own frequencies (README §6): python modes.py RUN_TOML

Numerical Hessian of every molecule in the minimized box; a Drude particle moves with its atom. Inside the HIP image.
"""

import sys
import tomllib
from pathlib import Path

import numpy as np
import openmm as mm
from ucmd_bridge.drude import relax_drudes, start_positions
from ucmd_bridge.model import NonbondedSettings, build_system
from ucmd_bridge.package import load

T, DT, STEP = 298.15, 0.001, 2e-5
run_toml = Path(sys.argv[1])
plan = tomllib.loads(run_toml.read_text())
top = load(run_toml.parent / plan["system"])
system, _ = build_system(top, NonbondedSettings.from_provider(plan["providers"][0]))
masses = np.array([system.getParticleMass(i)._value for i in range(system.getNumParticles())])
n_mol = int(np.max(top.molecule_index)) + 1
n = top.n_atoms // n_mol
x = relax_drudes(system, top, start_positions(top, top.positions_nm), "CPU", top.cell_nm)
ctx = mm.Context(system, mm.VerletIntegrator(DT), mm.Platform.getPlatformByName("CPU"))
ctx.setPeriodicBoxVectors(*(mm.Vec3(*row) for row in np.asarray(top.cell_nm)))
owner = np.concatenate([np.arange(top.n_atoms), np.asarray(top.drude.atom)])
m = np.bincount(owner, weights=masses)[:n]


def atom_forces(y: np.ndarray) -> np.ndarray:
    ctx.setPositions(y)
    f = np.zeros((top.n_atoms, 3))
    np.add.at(f, owner, ctx.getState(getForces=True).getForces(asNumpy=True)._value)
    return f.reshape(n_mol, 3 * n)


hess = np.empty((n_mol, 3 * n, 3 * n))
for a in range(n):
    for k in range(3):
        y = np.repeat(x[None], 2, axis=0)
        y[0, owner % n == a, k] += STEP
        y[1, owner % n == a, k] -= STEP
        hess[:, 3 * a + k] = -(atom_forces(y[0]) - atom_forces(y[1])) / (2 * STEP)
root = np.sqrt(np.repeat(m, 3))
hess = (hess + hess.transpose(0, 2, 1)) / 2 / np.outer(root, root)
w2 = np.clip(np.linalg.eigvalsh(hess)[:, 6:], 0, None)
z2 = w2 * (DT / 2) ** 2
print("median frequencies / cm-1:", np.round(np.median(np.sqrt(w2), axis=0) / 0.18836516).astype(int))
shadow = (np.arcsin(np.sqrt(z2)) / np.sqrt(z2) / np.sqrt(1 - z2) * (1 - z2)) if (z2 > 0).all() else None
print(f"Langevin, every mode by itself:      internal {T * (1 / (1 - z2)).mean():.2f} K")
if shadow is not None:
    ratio, part = (1 / shadow).mean(), (3 * n - 6) / (3 * n)
    print(f"Langevin, modes exchange heat fast:  internal {T * ratio:.2f} K")
    slow = T / (part * ratio + 1 - part)
    print(f"Nose-Hoover on the mean temperature: centres {slow:.2f} K, internal {slow * ratio:.2f} K (step effect alone)")
