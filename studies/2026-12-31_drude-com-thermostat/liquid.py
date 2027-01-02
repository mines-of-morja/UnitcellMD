"""R0's neat EMC with a thermostat group for the molecule centres (README §2). Inside the HIP image.

    python liquid.py --run-toml RUN_TOML --reference REF_DIR --steps N --out DIR [--platform HIP]

The System is the bridge's own (`ucmd_bridge.model.build_system`), as in arm L. OpenMM's DrudeNoseHooverIntegrator moves
the particles and holds the Drude motion at 1 K; its chain for the atoms is switched off (relaxation time 10⁶ ps). Every
EVERY steps `groups.GroupThermostat` acts on the atoms instead. Continues from its checkpoint. Exit 0 done, 3 time limit.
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
from motion import temperatures  # ../2026-12-30_r0-emc-thermostat-test
from openmm import unit
from ucmd_bridge.constants import BOLTZMANN_KJMOL_K
from ucmd_bridge.drude import core_drude_distances, kinetic_parts, relax_drudes, start_positions, start_velocities
from ucmd_bridge.model import NonbondedSettings, build_system
from ucmd_bridge.package import load

from groups import GroupThermostat

DT_PS, EVERY, SAMPLE_EVERY, SAVE_EVERY = 0.001, 10, 200, 50_000
CENTRES_EVERY = 1000  # positions of the molecule centres, for D
COLS = ["step", "centres_K", "rotation_K", "internal_K", "all_K", "drude_K", "potential_kjmol", "conserved_kjmol", "drude_max_nm"]


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--run-toml", type=Path, required=True)
    ap.add_argument("--reference", type=Path, required=True)
    ap.add_argument("--steps", type=int, required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--platform", default="HIP")
    ap.add_argument("--save-every", type=int, default=SAVE_EVERY)
    ap.add_argument("--limit-s", type=float, default=21600.0)
    ap.add_argument("--smoke", action="store_true", help="plumbing test: the start check is only reported")
    a = ap.parse_args()
    began = time.perf_counter()
    a.out.mkdir(parents=True, exist_ok=True)
    plan = tomllib.loads(a.run_toml.read_text())
    target, tau, seed = plan["thermostat"]["temperature_K"], plan["thermostat"]["tau_ps"], plan["run"]["seed"]
    chain, drude = plan["thermostat"]["chain_length"], plan["drude"]
    top = load(a.run_toml.parent / plan["system"])
    system, _ = build_system(top, NonbondedSettings.from_provider(plan["providers"][0]))
    system.addForce(mm.CMMotionRemover(plan["momentum"]["remove_com_every"]))
    masses = np.array([system.getParticleMass(i).value_in_unit(unit.dalton) for i in range(system.getNumParticles())])
    n, mol = top.n_atoms, np.asarray(top.molecule_index, dtype=int)
    owner = np.concatenate([np.arange(n), np.asarray(top.drude.atom)])
    groups = GroupThermostat(masses, owner, mol, target, tau)
    m_atom, m_mol = groups.m_atom, groups.m_mol

    integ = mm.DrudeNoseHooverIntegrator(target, 1e-6, drude["temperature_K"], 1 / drude["tau_ps"], DT_PS, chain)
    integ.setMaxDrudeDistance(0.0)  # no wall, as in the bridge
    props = {"Precision": "double"} if a.platform == "HIP" else {}
    ctx = mm.Context(system, integ, mm.Platform.getPlatformByName(a.platform), props)

    ref, f_ref = json.loads((a.reference / "reference.json").read_text()), np.load(a.reference / "forces.npy")
    ctx.setPeriodicBoxVectors(*(mm.Vec3(*row) for row in ref["cell_nm"]))
    ctx.setPositions(np.load(a.reference / "positions.npy"))
    st = ctx.getState(getEnergy=True, getForces=True)
    de = abs(st.getPotentialEnergy()._value - ref["energy_kjmol"]) / abs(ref["energy_kjmol"])
    df = float(np.abs(st.getForces(asNumpy=True)._value - f_ref).max() / np.abs(f_ref).max())
    print(f"start check: energy {de:.1e}, forces {df:.1e} (limits 1e-06, 1e-05)", flush=True)
    if not a.smoke and (de > 1e-6 or df > 1e-5):
        print("start check failed; no run", file=sys.stderr)
        return 1

    table, centres, chk, prog = (a.out / x for x in ("temperatures.tsv", "centres.f64", "checkpoint.chk", "progress.json"))
    if prog.is_file():
        saved = json.loads(prog.read_text())
        step = saved["step"]
        ctx.loadCheckpoint(chk.read_bytes())
        groups.set_state(saved["chains"])
        rows = [r for r in table.read_text().splitlines() if r.startswith("#") or int(r.split("\t")[0]) <= step]
        table.write_text("\n".join(rows) + "\n")
        with centres.open("r+b") as fh:  # one frame is n_mol × 3 numbers of 8 bytes
            fh.truncate(step // CENTRES_EVERY * len(m_mol) * 24)
        print(f"continue from step {step}")
    else:
        step = 0
        x = relax_drudes(system, top, start_positions(top, top.positions_nm), "CPU", top.cell_nm)
        ctx.setPeriodicBoxVectors(*(mm.Vec3(*row) for row in np.asarray(top.cell_nm)))
        ctx.setPositions(x)
        rng = np.random.default_rng(seed)
        ctx.setVelocities(start_velocities(top, rng.normal(size=(n, 3)) * np.sqrt(BOLTZMANN_KJMOL_K * target / m_atom)[:, None]))
        table.write_text("# " + "\t".join(COLS) + "\n")
        centres.write_bytes(b"")
        info = {"openmm": mm.__version__, "platform": a.platform, "seed": seed, "target_K": target, "tau_ps": tau, "dt_ps": DT_PS,
                "thermostat_every_steps": EVERY, "molecules": len(m_mol), "atoms": n, "start_check": {"energy": de, "forces": df}}  # fmt: skip
        (a.out / "run.json").write_text(json.dumps(info, indent=1) + "\n")

    t0, first, buf, frames = time.perf_counter(), step, [], []
    while step < a.steps:
        integ.step(EVERY)
        step += EVERY
        v = np.asarray(ctx.getState(getVelocities=True).getVelocities(asNumpy=True)._value)
        v = groups.apply(v, EVERY * DT_PS)
        ctx.setVelocities(v)
        if step % SAMPLE_EVERY == 0:
            s = ctx.getState(getEnergy=True, getPositions=True)
            x, u = np.asarray(s.getPositions(asNumpy=True)._value), s.getPotentialEnergy()._value
            va = np.stack([np.bincount(owner, weights=masses * v[:, k]) for k in range(3)], axis=1) / m_atom[:, None]
            t = temperatures(x[:n], va, m_atom, mol, com_removed=True)
            k_atoms, k_drude = kinetic_parts(top, masses, v)
            t["drude_K"] = 2 * k_drude / (3 * len(top.drude.atom) * BOLTZMANN_KJMOL_K)
            conserved = u + k_atoms + k_drude + integ.computeHeatBathEnergy()._value + groups.energy()
            if not np.isfinite([u, conserved, *t.values()]).all():
                print(f"not finite at step {step}", file=sys.stderr)
                return 1
            far = float(core_drude_distances(top, x).max())
            buf.append("\t".join([str(step), *(f"{t[c]:.4f}" for c in COLS[1:6]), f"{u:.4f}", f"{conserved:.4f}", f"{far:.6f}"]))
            if step % CENTRES_EVERY == 0:
                frames.append(np.stack([np.bincount(mol, weights=m_atom * x[:n, k]) for k in range(3)], axis=1) / m_mol[:, None])
        if step % a.save_every == 0 or step >= a.steps:
            with table.open("a") as fh:
                fh.writelines(line + "\n" for line in buf)
            with centres.open("ab") as fh:
                fh.write(np.array(frames, dtype="<f8").tobytes())
            buf, frames = [], []
            chk.write_bytes(ctx.createCheckpoint())
            prog.write_text(json.dumps({"step": step, "chains": groups.state()}) + "\n")
            speed = (step - first) * DT_PS / 1000 / (time.perf_counter() - t0) * 86400
            print(f"step {step} of {a.steps} ({speed:.1f} ns/day)", flush=True)
            if step < a.steps and time.perf_counter() - began > a.limit_s:
                print("time limit; submit the same command again")
                return 3
    print(f"done: {a.steps} steps")
    return 0


if __name__ == "__main__":
    sys.exit(main())
