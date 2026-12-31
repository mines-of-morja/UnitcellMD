"""Where does the conserved energy of arm L come from? (README §7) Inside the HIP image; one line of JSON per case.

    python drift.py --run-toml RUN_TOML --out DIR [--platform HIP] [--ps 200]

Every case starts from arm L's last frame (atoms; Drude particles relaxed, at rest relative to their cores).
The first 20 ps are left out of the slope: the Drude motion settles there. Finished cases are skipped.
"""

import argparse
import json
import sys
import time
import tomllib
from pathlib import Path

import h5py
import numpy as np
import openmm as mm
from ucmd_bridge.constants import BOLTZMANN_KJMOL_K
from ucmd_bridge.drude import kinetic_parts, relax_drudes, start_positions, start_velocities
from ucmd_bridge.model import NonbondedSettings, build_system
from ucmd_bridge.package import load

CASES = {  # name: (time step / fs, relaxation time of the Drude thermostat / ps; None = no thermostat at all)
    "nh_1fs": (1.0, 0.05),  # arm L's own settings: must give its +3.02 kJ/mol/ps
    "nve_1fs": (1.0, None),
    "nh_05fs": (0.5, 0.05),
    "nh_1fs_weak_drude": (1.0, 0.5),
}

ap = argparse.ArgumentParser()
ap.add_argument("--run-toml", type=Path, required=True)
ap.add_argument("--out", type=Path, required=True)
ap.add_argument("--platform", default="HIP")
ap.add_argument("--ps", type=float, default=200.0)
ap.add_argument("--skip-ps", type=float, default=20.0)
a = ap.parse_args()
a.out.mkdir(parents=True, exist_ok=True)
plan = tomllib.loads(a.run_toml.read_text())
top = load(a.run_toml.parent / plan["system"])
target = plan["thermostat"]["temperature_K"]
with h5py.File(a.run_toml.parent / "out/trajectory.h5") as f:
    g = f["particles/all"]
    xa, va = (g[f"{k}/value"][-1].astype(float) for k in ("position", "velocity"))

for name, (dt_fs, tau_drude) in CASES.items():
    done = a.out / f"{name}.json"
    if done.is_file():
        continue
    system, _ = build_system(top, NonbondedSettings.from_provider(plan["providers"][0]))
    masses = np.array([system.getParticleMass(i)._value for i in range(system.getNumParticles())])
    if tau_drude is None:
        integ = mm.VerletIntegrator(dt_fs / 1000)
    else:
        integ = mm.DrudeNoseHooverIntegrator(target, 1 / 0.2, 1.0, 1 / tau_drude, dt_fs / 1000, 3)
        integ.setMaxDrudeDistance(0.0)
    props = {"Precision": "double"} if a.platform == "HIP" else {}
    ctx = mm.Context(system, integ, mm.Platform.getPlatformByName(a.platform), props)
    ctx.setPeriodicBoxVectors(*(mm.Vec3(*row) for row in np.asarray(top.cell_nm)))
    ctx.setPositions(relax_drudes(system, top, start_positions(top, xa), "CPU", top.cell_nm))
    ctx.setVelocities(start_velocities(top, va))
    t0, rows = time.perf_counter(), []
    for k in range(1, round(a.ps / 0.2) + 1):
        integ.step(round(200 / dt_fs))
        s = ctx.getState(getEnergy=True, getVelocities=True)
        u = s.getPotentialEnergy()._value
        atoms, drude = kinetic_parts(top, masses, np.asarray(s.getVelocities(asNumpy=True)._value))
        bath = 0.0 if tau_drude is None else integ.computeHeatBathEnergy()._value
        rows.append([0.2 * k, u + atoms + drude + bath, u, atoms, drude, bath])
        if not np.isfinite(rows[-1]).all():
            sys.exit(f"{name}: not finite at {0.2 * k:.1f} ps")
    d = np.array(rows)
    np.savetxt(a.out / f"{name}.tsv", d, header="time_ps conserved potential kinetic_atoms kinetic_drude bath", fmt="%.6f")
    d = d[d[:, 0] > a.skip_ps]
    blocks = [np.polyfit(b[:, 0], b[:, 1], 1)[0] for b in np.array_split(d, min(5, len(d) // 2))]
    res = {
        "case": name, "dt_fs": dt_fs, "platform": a.platform, "ps": a.ps,
        "slope_kjmol_ps": float(np.polyfit(d[:, 0], d[:, 1], 1)[0]),
        "slope_blocks": [round(float(b), 3) for b in blocks],
        "atoms_K": float(2 * d[:, 3].mean() / ((3 * top.n_atoms - 3) * BOLTZMANN_KJMOL_K)),
        "drude_K": float(2 * d[:, 4].mean() / (3 * len(top.drude.atom) * BOLTZMANN_KJMOL_K)),
        "seconds": round(time.perf_counter() - t0),
    }  # fmt: skip
    print(json.dumps(res), flush=True)
    if a.platform == "HIP":
        done.write_text(json.dumps(res) + "\n")
