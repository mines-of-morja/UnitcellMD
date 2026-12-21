"""One plain-OpenMM reference run of this study (README §2), inside the OpenMM image. Not a ucmd run.

The System is built by `tools/oracle` (`load_topology`, `molecular_system`), not by the bridge, and integrated by
OpenMM's own `NoseHooverIntegrator`. Steps:

1. Identity check (validity condition 1): the oracle's energy and forces at the ucmd engine's reference configuration
   of the V-1 run (`out/backend-reference`) on OpenMM's double-precision Reference platform, with the analytic LJ tail,
   against the engine's CPU values, with the bridge's metric and the tolerances stored in that reference.
2. NVT run of `--steps` steps at 1 fs from Maxwell–Boltzmann velocities at `--t-set`, a frame (unwrapped positions,
   velocities, box) every 1000 steps into `out/trajectory.h5` (h5md_min), a checkpoint every 50 frames. A run that
   finds a checkpoint continues from it. After `--limit-s` seconds it stops at the next checkpoint (exit 3).

    python ref_run.py --package P.ucsys --reference REF_DIR --t-set 294.12 --seed 1 --steps 600000 --out DIR
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import h5md_min

CUTOFF_NM = 1.4  # V-1 run.toml
EWALD_TOLERANCE = 1e-5  # V-1 run.toml
TIMESTEP_PS = 0.001  # V-1: 1 fs
NHC_COLLISION_PER_PS = 1.0  # V-1: tau = 1 ps
NHC_CHAIN = 3  # V-1: chain_length = 3
COM_EVERY = 100  # V-1: remove_com_every = 100
FRAME_EVERY = 1000  # V-1: trajectory every 1000 steps
CHECKPOINT_FRAMES = 50


def identity_check(oracle, pkg_dir: Path, ref_dir: Path) -> dict:
    import openmm as mm
    from openmm import unit

    ref = json.loads((ref_dir / "reference.json").read_text())
    top = oracle.load_topology(pkg_dir)
    system = oracle.molecular_system(top, cutoff_nm=CUTOFF_NM, lj_mode="truncate", ewald_tolerance=EWALD_TOLERANCE)
    cell = np.array(ref["cell_nm"], dtype=float)
    context = mm.Context(system, mm.VerletIntegrator(0.001), mm.Platform.getPlatformByName("Reference"))
    context.setPeriodicBoxVectors(*(mm.Vec3(*row) for row in cell))
    context.setPositions(np.load(ref_dir / "positions.npy"))
    state = context.getState(getEnergy=True, getForces=True)
    # the tail over atom-type pairs, as the oracle computes it (load_package refuses bonded packages)
    lj_pkg = oracle.Package(top.name, top.positions_nm, cell, top.masses_amu, top.charges_e, top.sigma_nm,
                            top.epsilon_kjmol, top.combination_rule, top.pairs)  # fmt: skip
    tail = oracle.lj_dispersion_correction_types(lj_pkg, CUTOFF_NM)
    energy = state.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole) + tail
    forces = state.getForces(asNumpy=True).value_in_unit(unit.kilojoule_per_mole / unit.nanometer)
    forces_ref = np.load(ref_dir / "forces.npy")
    e_ref = float(ref["energy_kjmol"])
    de = abs(energy - e_ref) / max(abs(e_ref), 1.0)  # the bridge's metric (openmm_backend.conformance)
    df = float(np.abs(forces - forces_ref).max() / np.abs(forces_ref).max())
    return {
        "reference_engine": ref.get("engine"),
        "reference_system_sha256": ref.get("system_sha256"),
        "energy_kjmol": energy,
        "tail_kjmol": tail,
        "reference_energy_kjmol": e_ref,
        "energy_relative": de,
        "force_max_relative": df,
        "tolerance_energy_relative": ref["tolerance_energy_relative"],
        "tolerance_force_relative": ref["tolerance_force_relative"],
        "ok": de <= ref["tolerance_energy_relative"] and df <= ref["tolerance_force_relative"],
    }


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--package", type=Path, required=True)
    ap.add_argument("--reference", type=Path, required=True)
    ap.add_argument("--oracle", type=Path, required=True, help="tools/oracle")
    ap.add_argument("--t-set", type=float, required=True)
    ap.add_argument("--seed", type=int, required=True)
    ap.add_argument("--steps", type=int, required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--limit-s", type=float, default=6600.0)
    ap.add_argument("--platform", default="HIP")
    ap.add_argument("--precision", default="mixed")
    args = ap.parse_args()
    started = time.perf_counter()

    import openmm as mm
    from openmm import unit

    sys.path.insert(0, str(args.oracle))
    import oracle

    out = args.out
    out.mkdir(parents=True, exist_ok=True)
    ident_path = out / "identity.json"
    if not ident_path.is_file():
        ident = identity_check(oracle, args.package, args.reference)
        ident_path.write_text(json.dumps(ident, indent=1) + "\n")
    ident = json.loads(ident_path.read_text())
    print(f"identity: energy {ident['energy_relative']:.1e}, forces {ident['force_max_relative']:.1e} "
          f"(tolerances {ident['tolerance_energy_relative']:.0e}, {ident['tolerance_force_relative']:.0e})")  # fmt: skip
    if not ident["ok"]:
        print("identity check failed: the oracle's model is not the engine's; no run", file=sys.stderr)
        return 2

    system_text = (args.package / "system.json").read_text(encoding="utf-8")
    top = oracle.load_topology(args.package)
    system = oracle.molecular_system(top, cutoff_nm=CUTOFF_NM, lj_mode="truncate", ewald_tolerance=EWALD_TOLERANCE)
    # The LJ tail is a constant at fixed volume: no force, so it is left out of the dynamics.
    system.addForce(mm.CMMotionRemover(COM_EVERY))
    integrator = mm.NoseHooverIntegrator(args.t_set * unit.kelvin, NHC_COLLISION_PER_PS / unit.picosecond,
                                         TIMESTEP_PS * unit.picosecond, NHC_CHAIN)  # fmt: skip
    platform = mm.Platform.getPlatformByName(args.platform)
    props = {"Precision": args.precision} if args.platform in ("HIP", "CUDA", "OpenCL") else {}
    context = mm.Context(system, integrator, platform, props)

    traj, chk, prog = out / "trajectory.h5", out / "checkpoint.chk", out / "progress.json"
    if chk.is_file() and prog.is_file():
        p = json.loads(prog.read_text())
        context.loadCheckpoint(chk.read_bytes())
        h5md_min.truncate(traj, p["frames"])
        step = p["step"]
        print(f"continue from step {step} ({p['frames']} frames)")
    else:
        context.setPeriodicBoxVectors(*(mm.Vec3(*row) for row in top.cell_nm))
        context.setPositions(top.positions_nm)
        context.setVelocitiesToTemperature(args.t_set * unit.kelvin, args.seed)
        provenance = {
            "tool": "studies/2026-12-21_emc-openmm-crosscheck/ref_run.py",
            "openmm_version": mm.__version__,
            "platform": f"{args.platform} {args.precision}",
            "image": os.environ.get("UCMD_OPENMM_IMAGE", "?"),
            "image_id": os.environ.get("UCMD_OPENMM_IMAGE_ID", "?"),
            "system_json_sha256": hashlib.sha256(system_text.encode()).hexdigest(),
            "integrator": f"NoseHooverIntegrator T={args.t_set} K, {NHC_COLLISION_PER_PS}/ps, chain {NHC_CHAIN}, "
            f"dt {TIMESTEP_PS} ps; CMMotionRemover {COM_EVERY}; LJ truncate {CUTOFF_NM} nm; PME {EWALD_TOLERANCE}",
            "seed": str(args.seed),
        }
        h5md_min.create(traj, system_text, provenance)
        step = 0

    def frame() -> tuple:
        st = context.getState(getPositions=True, getVelocities=True, enforcePeriodicBox=False)
        return (
            st.getPositions(asNumpy=True).value_in_unit(unit.nanometer),
            st.getVelocities(asNumpy=True).value_in_unit(unit.nanometer / unit.picosecond),
            np.array(st.getPeriodicBoxVectors(asNumpy=True).value_in_unit(unit.nanometer)),
        )

    buf: dict[str, list] = {"s": [], "t": [], "x": [], "v": [], "b": []}
    if step == 0:
        x, v, b = frame()
        for k, val in zip("stxvb", (0, 0.0, x, v, b), strict=True):
            buf[k].append(val)
    t0, step0 = time.perf_counter(), step
    while step < args.steps:
        integrator.step(FRAME_EVERY)
        step += FRAME_EVERY
        x, v, b = frame()
        for k, val in zip("stxvb", (step, step * TIMESTEP_PS, x, v, b), strict=True):
            buf[k].append(val)
        if len(buf["s"]) >= CHECKPOINT_FRAMES or step >= args.steps:
            if not (np.isfinite(x).all() and np.isfinite(v).all()):
                print(f"non-finite state at step {step}", file=sys.stderr)
                return 1
            n = h5md_min.append(traj, buf["s"], buf["t"], buf["x"], buf["v"], buf["b"])
            buf = {k: [] for k in buf}
            chk.write_bytes(context.createCheckpoint())
            prog.write_text(json.dumps({"step": step, "frames": n}) + "\n")
            rate = ((step - step0) * TIMESTEP_PS) / max(time.perf_counter() - t0, 1e-9) * 86400 / 1000
            print(f"step {step} of {args.steps}, {n} frames ({rate:.1f} ns/day this session)", flush=True)
            if step < args.steps and time.perf_counter() - started > args.limit_s:
                print("stopped at the time limit; submit the same run again")
                return 3
    print(f"done: {args.steps} steps")
    return 0


if __name__ == "__main__":
    sys.exit(main())
