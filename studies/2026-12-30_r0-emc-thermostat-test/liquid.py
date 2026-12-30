"""R0's neat EMC in plain OpenMM with a Langevin instead of a Nosé–Hoover thermostat (README §2). Inside the HIP image.

    python liquid.py --run-toml RUN_TOML --reference REF_DIR --steps N --out DIR [--platform HIP --precision double]

The System is the bridge's own (`ucmd_bridge.model.build_system`), the same model and settings as arm L. Before the
run its energy and forces are compared with the Rust engine's on the run's platform, with the limits stored there.
Writes temperatures.tsv (one row per SAMPLE_EVERY steps); continues from its checkpoint. Exit 0 done, 3 time limit.
"""

from __future__ import annotations

import argparse
import json
import sys
import time
import tomllib
from pathlib import Path

import numpy as np
import openmm as mm
from openmm import unit
from ucmd_bridge.constants import BOLTZMANN_KJMOL_K
from ucmd_bridge.drude import atom_velocities, core_drude_distances, relax_drudes, start_positions, start_velocities
from ucmd_bridge.model import NonbondedSettings, build_system
from ucmd_bridge.package import load

from motion import temperatures

DT_PS, FRICTION, DRUDE_K, DRUDE_FRICTION = 0.001, 5.0, 1.0, 20.0
SAMPLE_EVERY, SAVE_EVERY = 200, 50_000
KJ, NM = unit.kilojoule_per_mole, unit.nanometer
COLS = ["step", "centres_K", "rotation_K", "internal_K", "all_K", "potential_kjmol", "drude_max_nm"]


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--run-toml", type=Path, required=True)
    ap.add_argument("--reference", type=Path, required=True)
    ap.add_argument("--steps", type=int, required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--seed", type=int, default=20261230)
    ap.add_argument("--platform", default="HIP")
    ap.add_argument("--precision", default="double")
    ap.add_argument("--limit-s", type=float, default=6600.0)
    ap.add_argument("--smoke", action="store_true", help="plumbing test: do not stop at the start check")
    a = ap.parse_args()
    began = time.perf_counter()
    a.out.mkdir(parents=True, exist_ok=True)
    plan = tomllib.loads(a.run_toml.read_text())
    target = plan["thermostat"]["temperature_K"]
    top = load(a.run_toml.parent / plan["system"])
    system, _ = build_system(top, NonbondedSettings.from_provider(plan["providers"][0]))
    masses = np.array([system.getParticleMass(i).value_in_unit(unit.dalton) for i in range(system.getNumParticles())])
    m_atom = masses[: top.n_atoms].copy()
    m_atom[top.drude.atom] += masses[top.n_atoms :]
    mol = np.asarray(top.molecule_index, dtype=int)

    integ = mm.DrudeLangevinIntegrator(target, FRICTION, DRUDE_K, DRUDE_FRICTION, DT_PS)
    integ.setMaxDrudeDistance(0.0)  # no wall, as in the bridge
    integ.setRandomNumberSeed(a.seed)
    props = {"Precision": a.precision} if a.platform == "HIP" else {}
    ctx = mm.Context(system, integ, mm.Platform.getPlatformByName(a.platform), props)

    ref = json.loads((a.reference / "reference.json").read_text())
    f_ref = np.load(a.reference / "forces.npy")
    ctx.setPeriodicBoxVectors(*(mm.Vec3(*row) for row in ref["cell_nm"]))
    ctx.setPositions(np.load(a.reference / "positions.npy"))
    st = ctx.getState(getEnergy=True, getForces=True)
    de = abs(st.getPotentialEnergy().value_in_unit(KJ) - ref["energy_kjmol"]) / abs(ref["energy_kjmol"])
    df = float(np.abs(st.getForces(asNumpy=True).value_in_unit(KJ / NM) - f_ref).max() / np.abs(f_ref).max())
    print(f"start check: energy {de:.1e}, forces {df:.1e} (limits 1e-06, 1e-05)", flush=True)
    if a.smoke:
        print("smoke test: the start check is only reported (single-precision platform); not a result")
    elif de > 1e-6 or df > 1e-5:
        print("start check failed; no run", file=sys.stderr)
        return 1

    table, chk, prog = a.out / "temperatures.tsv", a.out / "checkpoint.chk", a.out / "progress.json"
    if prog.is_file():
        step = json.loads(prog.read_text())["step"]
        ctx.loadCheckpoint(chk.read_bytes())
        rows = [r for r in table.read_text().splitlines() if r.startswith("#") or int(r.split("\t")[0]) <= step]
        table.write_text("\n".join(rows) + "\n")
        print(f"continue from step {step}")
    else:
        step = 0
        x = relax_drudes(system, top, start_positions(top, top.positions_nm), "CPU", top.cell_nm)
        ctx.setPeriodicBoxVectors(*(mm.Vec3(*row) for row in np.asarray(top.cell_nm)))
        ctx.setPositions(x)
        rng = np.random.default_rng(a.seed)
        v = rng.normal(size=(top.n_atoms, 3)) * np.sqrt(BOLTZMANN_KJMOL_K * target / m_atom)[:, None]
        ctx.setVelocities(start_velocities(top, v))
        table.write_text("# " + "\t".join(COLS) + "\n")
        info = {"openmm": mm.__version__, "platform": f"{a.platform} {a.precision}", "seed": a.seed, "target_K": target,
                "friction_per_ps": FRICTION, "drude_K": DRUDE_K, "drude_friction_per_ps": DRUDE_FRICTION,
                "dt_ps": DT_PS, "molecules": int(mol.max()) + 1, "atoms": top.n_atoms,
                "start_check": {"energy": de, "forces": df}}  # fmt: skip
        (a.out / "run.json").write_text(json.dumps(info, indent=1) + "\n")

    t0, first, buf = time.perf_counter(), step, []
    while step < a.steps:
        integ.step(SAMPLE_EVERY)
        step += SAMPLE_EVERY
        s = ctx.getState(getEnergy=True, getPositions=True, getVelocities=True)
        x = np.asarray(s.getPositions(asNumpy=True).value_in_unit(NM))
        v = atom_velocities(top, masses, np.asarray(s.getVelocities(asNumpy=True).value_in_unit(NM / unit.picosecond)))
        t = temperatures(x[: top.n_atoms], v, m_atom, mol, com_removed=False)
        u = s.getPotentialEnergy().value_in_unit(KJ)
        if not np.isfinite([u, *t.values()]).all():
            print(f"not finite at step {step}", file=sys.stderr)
            return 1
        far = float(core_drude_distances(top, x).max())
        buf.append("\t".join([str(step), *(f"{t[c]:.4f}" for c in COLS[1:5]), f"{u:.4f}", f"{far:.6f}"]))
        if step % SAVE_EVERY == 0 or step >= a.steps:
            with table.open("a") as fh:
                fh.write("\n".join(buf) + "\n")
            buf = []
            chk.write_bytes(ctx.createCheckpoint())
            prog.write_text(json.dumps({"step": step}) + "\n")
            speed = (step - first) * DT_PS / 1000 / (time.perf_counter() - t0) * 86400
            print(f"step {step} of {a.steps} ({speed:.1f} ns/day)", flush=True)
            if step < a.steps and time.perf_counter() - began > a.limit_s:
                print("time limit; submit the same command again")
                return 3
    print(f"done: {a.steps} steps")
    return 0


if __name__ == "__main__":
    sys.exit(main())
