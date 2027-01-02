"""Neat EMC, one variant between M1 and R0 (README §2): NVT with the two-group thermostat. Inside the HIP image.

    python ladder.py --package DIR --run-toml ARM_L_RUN_TOML --steps N --out DIR [--platform HIP]

Without Drude particles: OpenMM's Verlet integrator, mixed precision. With them: OpenMM's Drude integrator as in the
prototype (../2026-12-31_drude-com-thermostat), double precision. Settings from arm L's run.toml. Exit 0 done, 3 time limit.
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
from groups import GroupThermostat  # ../2026-12-31_drude-com-thermostat
from motion import temperatures  # ../2026-12-30_r0-emc-thermostat-test
from ucmd_bridge.constants import BOLTZMANN_KJMOL_K
from ucmd_bridge.drude import relax_drudes, start_positions, start_velocities
from ucmd_bridge.model import NonbondedSettings, build_system
from ucmd_bridge.package import load

DT_PS, EVERY, SAMPLE_EVERY, CENTRES_EVERY = 0.001, 10, 200, 1000
CHECK_DISPLACEMENT_NM = 0.01  # as the engine's own start check
COLS = ["step", "centres_K", "rotation_K", "internal_K", "all_K", "potential_kjmol", "conserved_kjmol"]


def check_positions(top, seed: int) -> np.ndarray:
    """The start positions, every atom displaced by a Gaussian of 0.01 nm and every Drude particle by the same around its core: the rule
    of the engine's start check (ucmd-cli, `run_external_backend`). At a minimized start the forces are too small for a relative limit."""
    rng = np.random.default_rng(seed)
    x = np.asarray(top.positions_nm, dtype=float)
    x = x + rng.normal(scale=CHECK_DISPLACEMENT_NM, size=x.shape)
    if top.drude is None:
        return x
    x = start_positions(top, x)
    x[top.n_atoms :] += rng.normal(scale=CHECK_DISPLACEMENT_NM, size=x[top.n_atoms :].shape)
    return x


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--package", type=Path, required=True)
    ap.add_argument("--run-toml", type=Path, required=True)
    ap.add_argument("--steps", type=int, required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--platform", default="HIP")
    ap.add_argument("--save-every", type=int, default=50_000)
    ap.add_argument("--limit-s", type=float, default=21600.0)
    a = ap.parse_args()
    began = time.perf_counter()
    a.out.mkdir(parents=True, exist_ok=True)
    plan = tomllib.loads(a.run_toml.read_text())
    target, tau, seed = plan["thermostat"]["temperature_K"], plan["thermostat"]["tau_ps"], plan["run"]["seed"]
    top = load(a.package)
    settings = NonbondedSettings.from_provider(plan["providers"][0])
    system, _ = build_system(top, settings)
    system.addForce(mm.CMMotionRemover(plan["momentum"]["remove_com_every"]))
    masses = np.array([system.getParticleMass(i)._value for i in range(system.getNumParticles())])
    n, mol, polar = top.n_atoms, np.asarray(top.molecule_index, dtype=int), top.drude is not None
    owner = np.concatenate([np.arange(n), np.asarray(top.drude.atom)]) if polar else np.arange(n)
    groups = GroupThermostat(masses, owner, mol, target, tau)

    def integrator():
        if not polar:
            return mm.VerletIntegrator(DT_PS)
        d = plan["drude"]
        i = mm.DrudeNoseHooverIntegrator(target, 1e-6, d["temperature_K"], 1 / d["tau_ps"], DT_PS, 3)
        i.setMaxDrudeDistance(0.0)
        return i

    precision = "double" if polar else "mixed"
    integ = integrator()
    ctx = mm.Context(system, integ, mm.Platform.getPlatformByName(a.platform), {"Precision": precision} if a.platform == "HIP" else {})
    cell = [mm.Vec3(*row) for row in np.asarray(top.cell_nm)]
    ctx.setPeriodicBoxVectors(*cell)

    table, centres, chk, prog = (a.out / x for x in ("temperatures.tsv", "centres.f64", "checkpoint.chk", "progress.json"))
    if prog.is_file():
        saved = json.loads(prog.read_text())
        step = saved["step"]
        ctx.loadCheckpoint(chk.read_bytes())
        groups.set_state(saved["chains"])
        rows = [r for r in table.read_text().splitlines() if r.startswith("#") or int(r.split("\t")[0]) <= step]
        table.write_text("\n".join(rows) + "\n")
        with centres.open("r+b") as fh:
            fh.truncate(step // CENTRES_EVERY * len(groups.m_mol) * 24)
        print(f"continue from step {step}")
    else:
        step, x = 0, np.asarray(top.positions_nm, dtype=float)
        if polar:
            x = relax_drudes(system, top, start_positions(top, x), "CPU", top.cell_nm)
        # the same System in double precision on OpenMM's Reference platform; there is no engine reference for these packages
        ref = mm.Context(system, integrator(), mm.Platform.getPlatformByName("Reference"))
        states = []
        for c in (ref, ctx):
            c.setPeriodicBoxVectors(*cell)
            c.setPositions(check_positions(top, seed))
            s = c.getState(getEnergy=True, getForces=True)
            states.append((s.getPotentialEnergy()._value, np.asarray(s.getForces(asNumpy=True)._value)))
        del ref
        de = abs(states[1][0] - states[0][0]) / abs(states[0][0])
        df = float(np.abs(states[1][1] - states[0][1]).max() / np.abs(states[0][1]).max())
        limits = (1e-6, 1e-5 if polar else 1e-4)
        biggest = float(np.abs(states[0][1]).max())
        print(f"start check: energy {de:.1e} of {states[0][0]:.0f} kJ/mol, forces {df:.1e} of {biggest:.0f} kJ/mol/nm (limits {limits[0]:.0e}, {limits[1]:.0e})", flush=True)
        if a.platform == "CPU":
            print("CPU platform (single precision): the check is only reported; not a result")
        elif de > limits[0] or df > limits[1]:
            print("start check failed; no run", file=sys.stderr)
            return 1
        ctx.setPositions(x)
        v = np.random.default_rng(seed).normal(size=(n, 3)) * np.sqrt(BOLTZMANN_KJMOL_K * target / groups.m_atom)[:, None]
        ctx.setVelocities(start_velocities(top, v) if polar else v)
        table.write_text("# " + "\t".join(COLS) + "\n")
        centres.write_bytes(b"")
        info = {"openmm": mm.__version__, "platform": f"{a.platform} {precision}", "package": a.package.name, "seed": seed, "target_K": target,
                "dt_ps": DT_PS, "molecules": len(groups.m_mol), "start_check": {"energy": de, "forces": df}}  # fmt: skip
        (a.out / "run.json").write_text(json.dumps(info, indent=1) + "\n")

    t0, first, buf, frames = time.perf_counter(), step, [], []
    while step < a.steps:
        integ.step(EVERY)
        step += EVERY
        v = groups.apply(np.asarray(ctx.getState(getVelocities=True).getVelocities(asNumpy=True)._value), EVERY * DT_PS)
        ctx.setVelocities(v)
        if step % SAMPLE_EVERY == 0:
            s = ctx.getState(getEnergy=True, getPositions=True)
            x, u = np.asarray(s.getPositions(asNumpy=True)._value), s.getPotentialEnergy()._value
            vm, vi, _, _ = groups.split(v)
            t = temperatures(x[:n], vm[mol] + vi, groups.m_atom, mol, com_removed=True)
            bath = groups.energy() + (integ.computeHeatBathEnergy()._value if polar else 0.0)
            row = [*(t[c] for c in COLS[1:5]), u, u + 0.5 * float((masses[:, None] * v**2).sum()) + bath]
            if not np.isfinite(row).all():
                print(f"not finite at step {step}", file=sys.stderr)
                return 1
            buf.append("\t".join([str(step), *(f"{q:.4f}" for q in row)]) + "\n")
            if step % CENTRES_EVERY == 0:
                c = np.stack([np.bincount(mol, weights=groups.m_atom * x[:n, k]) for k in range(3)], axis=1)
                frames.append(c / groups.m_mol[:, None])
        if step % a.save_every == 0 or step >= a.steps:
            with table.open("a") as fh:
                fh.writelines(buf)
            with centres.open("ab") as fh:
                fh.write(np.array(frames, dtype="<f8").tobytes())
            buf, frames = [], []
            chk.write_bytes(ctx.createCheckpoint())
            prog.write_text(json.dumps({"step": step, "chains": groups.state()}) + "\n")
            if step % (10 * a.save_every) == 0 or step >= a.steps or step == a.save_every:
                speed = (step - first) * DT_PS / 1000 / (time.perf_counter() - t0) * 86400
                print(f"{a.package.stem}: step {step} of {a.steps} ({speed:.0f} ns/day)", flush=True)
            if step < a.steps and time.perf_counter() - began > a.limit_s:
                print("time limit; submit the same command again")
                return 3
    return 0


if __name__ == "__main__":
    sys.exit(main())
