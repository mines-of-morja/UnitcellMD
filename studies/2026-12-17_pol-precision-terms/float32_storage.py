"""Predict the energy error of OpenMM's GPU platforms from their 32-bit parameter storage (README §9).

    python float32_storage.py RUN_TOML REFERENCE_DIR [MEASURED_KJMOL]

OpenMM 8.5's common GPU code keeps these numbers as float32 in every precision mode, "double" included
(platforms/common/src: CommonCalcNonbondedForce.cpp, kernels/nonbondedParameters.cc, kernels/pmeExclusions.cc):
  - the particle charges q;
  - k_e q_i q_j of every excluded pair, whose reciprocal-space part is subtracted again;
  - q_i q_j of the 1-4 exceptions, and k_e times it;
  - q_i q_i in the Ewald self energy (a float times a float).
This script applies exactly these roundings and evaluates the rest in float64 (OpenMM's Reference platform, NumPy).
It reads the package and the conformance configuration only. No GPU is used, and no measured deviation enters.
"""

from __future__ import annotations

import json
import math
import sys
import tomllib
from pathlib import Path

import numpy as np
import openmm as mm
from openmm import unit
from ucmd_bridge.constants import COULOMB_KJMOL_NM_E2 as KE
from ucmd_bridge.model import NonbondedSettings, build_system
from ucmd_bridge.package import load


def f32(a) -> np.ndarray:
    return np.asarray(a, dtype=np.float32).astype(np.float64)


def main() -> None:
    run, ref_dir = Path(sys.argv[1]), Path(sys.argv[2])
    plan = tomllib.loads(run.read_text())
    system, _ = build_system(load(run.parent / plan["system"]), NonbondedSettings.from_provider(plan["providers"][0]))
    ref = json.loads((ref_dir / "reference.json").read_text())
    x = np.load(ref_dir / "positions.npy")
    nb = next(f for f in system.getForces() if isinstance(f, mm.NonbondedForce))
    alpha = nb.getPMEParameters()[0].value_in_unit(unit.nanometer**-1)
    e2 = unit.elementary_charge**2
    par = [nb.getParticleParameters(i) for i in range(nb.getNumParticles())]
    q = np.array([p[0].value_in_unit(unit.elementary_charge) for p in par])
    qf = f32(q)
    exc = [nb.getExceptionParameters(k) for k in range(nb.getNumExceptions())]
    i, j = np.array([e[0] for e in exc]), np.array([e[1] for e in exc])
    qq14 = np.array([e[2].value_in_unit(e2) for e in exc])
    r = np.linalg.norm(x[i] - x[j], axis=1)  # molecules are whole in the conformance configuration
    erf_r = np.array([math.erf(alpha * d) for d in r]) / r

    excluded = -float(np.sum((f32(KE * qf[i] * qf[j]) - KE * q[i] * q[j]) * erf_r))
    pairs14 = float(np.sum((f32(KE * f32(qq14)) - KE * qq14) / r))
    self_energy = -KE * alpha / math.sqrt(math.pi) * float(np.sum(f32(qf * qf)) - np.sum(q * q))

    # Direct-space pairs with rounded charges: Reference platform, minus the excluded pairs' share.
    for f in system.getForces():
        f.setForceGroup(0)
    nb.setForceGroup(1)
    nb.setReciprocalSpaceForceGroup(2)
    context = mm.Context(system, mm.VerletIntegrator(0.001), mm.Platform.getPlatformByName("Reference"))
    context.setPeriodicBoxVectors(*(mm.Vec3(*row) for row in ref["cell_nm"]))
    context.setPositions(x)

    def energy() -> float:
        return context.getState(getEnergy=True, groups={1}).getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)

    before = energy()
    for k, p in enumerate(par):
        nb.setParticleParameters(k, float(qf[k]), p[1], p[2])
    nb.updateParametersInContext(context)
    pairs = energy() - before + float(np.sum(KE * (qf[i] * qf[j] - q[i] * q[j]) * erf_r))

    direct = excluded + pairs14 + pairs
    out = {
        "excluded_pairs_kjmol": excluded,
        "pairs_1_4_kjmol": pairs14,
        "direct_space_pairs_kjmol": pairs,
        "direct_group_kjmol": direct,
        "reciprocal_group_kjmol": self_energy,
        "electrostatics_kjmol": direct + self_energy,
        "relative_to_conformance_energy": (direct + self_energy) / ref["energy_kjmol"],
        "largest_charge_e": float(np.abs(q).max()),
    }
    if len(sys.argv) > 3:
        out["measured_kjmol"] = float(sys.argv[3])
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
