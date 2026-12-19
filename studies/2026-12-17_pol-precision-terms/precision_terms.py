"""Where does the single-precision energy of a Drude package go wrong? (issue #73, option c; README here)

    python precision_terms.py RUN_TOML REFERENCE_DIR OUT_DIR [--platforms Reference,CPU]
                              [--timing-steps N]

RUN_TOML is the run.toml of the run whose conformance check failed (its system and provider settings are used);
REFERENCE_DIR is that run's `out/backend-reference` (the Rust engine's single point: positions, forces, energy).
`--platforms` names OpenMM platforms, with a precision for GPU platforms: `Reference,CPU` (the CPU job) or
`Reference,HIP:mixed,HIP:double` (the GPU job, in the HIP image). Reference must come first: it is the yardstick.

What it computes (nothing here changes the model; the system is the bridge's own, model.build_system):
1. Per force group (each Force its own group, PME reciprocal space separately) and per platform: the energy and the
   largest force deviation from Reference, on two configurations: `reference` (the conformance configuration) and
   `relaxed` (package positions, Drude particles relaxed, as a run starts). On `reference` also the conformance metrics
   against the Rust engine, as openmm_backend.conformance computes them.
2. The magnitudes that could cancel: the PME self energy and the reciprocal-space part of the core-own-Drude pairs,
   which the exclusion correction removes again (NumPy, float64).
3. Barostat-like moves: molecules (with their Drude particles) translated rigidly with their scaled centres for
   relative volume changes of +-5e-4, +-1e-3, +-2e-3; the error of Delta U per platform against Reference, in k_B T.
4. With `--timing-steps N` (GPU job only): ns/day of the DrudeNoseHooverIntegrator of the run (same box, same harness)
   for every non-Reference platform, so that mixed and double are timed alike.

Writes OUT_DIR/precision_terms.json and prints a table.
"""

from __future__ import annotations

import argparse
import json
import math
import time
import tomllib
from pathlib import Path

import numpy as np
import openmm as mm
from openmm import unit
from ucmd_bridge.constants import BOLTZMANN_KJMOL_K, COULOMB_KJMOL_NM_E2
from ucmd_bridge.drude import particle_charges, relax_drudes, start_positions, start_velocities
from ucmd_bridge.model import NonbondedSettings, build_system, pme_parameters
from ucmd_bridge.package import load

RECIPROCAL_GROUP = 31
VOLUME_STEPS = (-2e-3, -1e-3, -5e-4, 5e-4, 1e-3, 2e-3)  # relative volume changes of the barostat-like moves


def label(force: mm.Force) -> str:
    name = type(force).__name__
    if isinstance(force, mm.NonbondedForce):
        return "NonbondedForce: PME direct space and exclusion corrections"
    if isinstance(force, mm.CustomNonbondedForce):
        return name + (": Thole/TT pairs" if "qd1" in force.getEnergyFunction() else ": LJ")
    if isinstance(force, mm.CustomBondForce):
        return name + (": Thole/TT excluded and 1-4 pairs" if "qq" in force.getEnergyFunction() else ": LJ 1-4")
    return name


def make_context(system: mm.System, spec: str, cell) -> mm.Context:
    name, _, precision = spec.partition(":")
    props = {"Precision": precision} if precision else {}
    context = mm.Context(system, mm.VerletIntegrator(0.001), mm.Platform.getPlatformByName(name), props)
    context.setPeriodicBoxVectors(*(mm.Vec3(*row) for row in cell))
    return context


def evaluate(context: mm.Context, x: np.ndarray, cell, groups: list[int] | None) -> tuple[float, np.ndarray]:
    context.setPeriodicBoxVectors(*(mm.Vec3(*row) for row in cell))
    context.setPositions(x)
    kw = {} if groups is None else {"groups": set(groups)}
    state = context.getState(getEnergy=True, getForces=True, **kw)
    e = state.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
    f = state.getForces(asNumpy=True).value_in_unit(unit.kilojoule_per_mole / unit.nanometer)
    return float(e), np.asarray(f)


def molecules(top) -> list[np.ndarray]:
    """Particle indices per molecule: its atoms and their Drude particles."""
    owner = np.asarray(top.molecule_index, dtype=int)
    if top.drude is not None:
        owner = np.concatenate([owner, owner[np.asarray(top.drude.atom, dtype=int)]])
    return [np.flatnonzero(owner == m) for m in np.unique(owner)]


def scaled(x: np.ndarray, cell: np.ndarray, masses: np.ndarray, mols, dv: float) -> tuple[np.ndarray, np.ndarray]:
    """Each molecule translated rigidly so that its centre of mass scales with the cell (volume factor 1 + dv)."""
    s = (1.0 + dv) ** (1.0 / 3.0)
    y = x.copy()
    for idx in mols:
        m = masses[idx]
        centre = (m[:, None] * x[idx]).sum(axis=0) / m.sum()
        y[idx] += (s - 1.0) * centre
    return y, cell * s


def magnitudes(top, x: np.ndarray, alpha: float) -> dict:
    q = particle_charges(top)
    out = {
        "pme_self_kjmol": float(-COULOMB_KJMOL_NM_E2 * alpha / math.sqrt(math.pi) * np.sum(q**2)),
        "max_abs_charge_e": float(np.abs(q).max()),
    }
    if top.drude is not None:
        core = np.asarray(top.drude.atom, dtype=int)
        drude = top.n_atoms + np.arange(len(core))
        d = np.linalg.norm(x[core] - x[drude], axis=1)
        qq = q[core] * q[drude]
        # reciprocal-space energy of each core-own-Drude pair, which the exclusion correction subtracts again
        pair = COULOMB_KJMOL_NM_E2 * qq * np.array([math.erf(alpha * r) for r in d]) / d
        out["core_drude_reciprocal_kjmol"] = float(pair.sum())
        out["core_drude_distance_nm"] = [float(d.min()), float(d.mean()), float(d.max())]
    return out


def timing(system: mm.System, spec: str, top, x: np.ndarray, cell, plan: dict, steps: int) -> dict:
    name, _, precision = spec.partition(":")
    th, dr = plan["thermostat"], plan["drude"]
    dt_ps = plan["run"]["timestep_fs"] / 1000.0
    integ = mm.DrudeNoseHooverIntegrator(
        th["temperature_K"], 1 / th["tau_ps"], dr["temperature_K"], 1 / dr["tau_ps"], dt_ps, th["chain_length"]
    )
    integ.setMaxDrudeDistance(0.0)  # as the bridge: no wall
    props = {"Precision": precision} if precision else {}
    context = mm.Context(system, integ, mm.Platform.getPlatformByName(name), props)
    context.setPeriodicBoxVectors(*(mm.Vec3(*row) for row in cell))
    context.setPositions(x)
    rng = np.random.default_rng(20261217)
    m = np.asarray(top.masses_amu, dtype=float)
    v = rng.normal(size=(top.n_atoms, 3)) * np.sqrt(BOLTZMANN_KJMOL_K * th["temperature_K"] / m)[:, None]
    context.setVelocities(start_velocities(top, v - (m[:, None] * v).sum(0) / m.sum()))
    integ.step(200)  # warm-up and kernel compilation
    context.getState(getEnergy=True)
    t0 = time.perf_counter()
    integ.step(steps)
    state = context.getState(getEnergy=True, getPositions=True)
    seconds = time.perf_counter() - t0
    x_end = state.getPositions(asNumpy=True).value_in_unit(unit.nanometer)
    finite = bool(np.isfinite(np.asarray(x_end)).all())
    return {
        "steps": steps,
        "seconds": seconds,
        "ns_per_day": steps * dt_ps / 1000.0 / seconds * 86400,
        "finite": finite,
    }


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("run_toml", type=Path)
    ap.add_argument("reference_dir", type=Path)
    ap.add_argument("out_dir", type=Path)
    ap.add_argument("--platforms", default="Reference,CPU")
    ap.add_argument("--timing-steps", type=int, default=0)
    args = ap.parse_args()
    specs = args.platforms.split(",")
    if specs[0] != "Reference":
        raise SystemExit("--platforms must start with Reference")

    plan = tomllib.loads(args.run_toml.read_text())
    top = load(args.run_toml.parent / plan["system"])
    settings = NonbondedSettings.from_provider(plan["providers"][0])
    ref = json.loads((args.reference_dir / "reference.json").read_text())
    x_ref = np.load(args.reference_dir / "positions.npy")
    f_rust = np.load(args.reference_dir / "forces.npy")
    e_rust = float(ref["energy_kjmol"])
    cell_ref = np.asarray(ref["cell_nm"], dtype=float)

    system, _ = build_system(top, settings)
    groups = {}
    for k in range(system.getNumForces()):
        force = system.getForce(k)
        force.setForceGroup(k)
        groups[k] = label(force)
        if isinstance(force, mm.NonbondedForce):
            force.setReciprocalSpaceForceGroup(RECIPROCAL_GROUP)
            groups[RECIPROCAL_GROUP] = "NonbondedForce: PME reciprocal space"
    masses = np.array([system.getParticleMass(i).value_in_unit(unit.dalton) for i in range(system.getNumParticles())])

    cell_pkg = np.asarray(top.cell_nm, dtype=float)
    x_relaxed = relax_drudes(system, top, start_positions(top, top.positions_nm), "CPU", cell_pkg)
    configs = {"reference": (x_ref, cell_ref), "relaxed": (x_relaxed, cell_pkg)}
    alpha = pme_parameters(cell_ref, settings)[0]
    result = {
        "openmm": mm.__version__,
        "run_toml": str(args.run_toml),
        "particles": system.getNumParticles(),
        "alpha_per_nm": alpha,
        "groups": {str(k): v for k, v in groups.items()},
        "rust_energy_kjmol": e_rust,
        "magnitudes": {name: magnitudes(top, x, alpha) for name, (x, _) in configs.items()},
        "configs": {},
        "barostat_moves": {},
        "timing": {},
    }
    contexts = {spec: make_context(system, spec, cell_ref) for spec in specs}
    kt = BOLTZMANN_KJMOL_K * plan.get("thermostat", {}).get("temperature_K", 298.15)

    for cname, (x, cell) in configs.items():
        per = {}
        base = {}
        for spec, context in contexts.items():
            e_tot, f_tot = evaluate(context, x, cell, None)
            row = {"energy_kjmol": e_tot, "groups": {}}
            if cname == "reference":
                row["conformance_energy_relative"] = abs(e_tot - e_rust) / max(abs(e_rust), 1.0)
                row["conformance_force_relative"] = float(np.abs(f_tot - f_rust).max() / np.abs(f_rust).max())
            for k in groups:
                row["groups"][str(k)] = evaluate(context, x, cell, [k])
            per[spec] = row
            base[spec] = (e_tot, f_tot)
        e0, f0 = base["Reference"]
        fmax = float(np.abs(f0).max())
        out = {}
        for spec, row in per.items():
            groups_out = {}
            for k, (e, f) in row["groups"].items():
                er, fr = per["Reference"]["groups"][k]
                groups_out[k] = {
                    "energy_kjmol": e,
                    "minus_reference_kjmol": e - er,
                    "force_minus_reference_relative": float(np.abs(f - fr).max() / fmax),
                }
            out[spec] = {k: v for k, v in row.items() if k != "groups"}
            out[spec]["minus_reference_kjmol"] = row["energy_kjmol"] - e0
            out[spec]["force_minus_reference_relative"] = float(np.abs(base[spec][1] - f0).max() / fmax)
            out[spec]["groups"] = groups_out
        result["configs"][cname] = out

    x, cell = configs["relaxed"]
    mols = molecules(top)
    for dv in VOLUME_STEPS:
        y, cell_s = scaled(x, cell, masses, mols, dv)
        du = {spec: evaluate(c, y, cell_s, None)[0] - evaluate(c, x, cell, None)[0] for spec, c in contexts.items()}
        result["barostat_moves"][f"{dv:+.0e}"] = {
            spec: {"delta_u_kjmol": d, "error_kT": (d - du["Reference"]) / kt} for spec, d in du.items()
        }

    if args.timing_steps:
        for spec in specs[1:]:
            result["timing"][spec] = timing(system, spec, top, x, cell, plan, args.timing_steps)

    args.out_dir.mkdir(parents=True, exist_ok=True)
    (args.out_dir / "precision_terms.json").write_text(json.dumps(result, indent=1) + "\n")
    for cname, out in result["configs"].items():
        print(f"\n== configuration {cname}")
        for spec in specs[1:]:
            o = out[spec]
            extra = ""
            if cname == "reference":
                extra = f"; conformance {o['conformance_energy_relative']:.1e} / {o['conformance_force_relative']:.1e}"
            print(f"{spec}: E - E_Reference = {o['minus_reference_kjmol']:+.4f} kJ/mol{extra}")
            for k, g in o["groups"].items():
                e_ref = out["Reference"]["groups"][k]["energy_kjmol"]
                print(
                    f"   {groups[int(k)]:<60s} E_ref {e_ref:+15.3f}  dE {g['minus_reference_kjmol']:+.4f}"
                    f"  dF {g['force_minus_reference_relative']:.1e}"
                )
    print("\nmagnitudes:", json.dumps(result["magnitudes"]))
    for dv, row in result["barostat_moves"].items():
        print(f"volume {dv}: " + ", ".join(f"{s} {v['error_kT']:+.3f} kT" for s, v in row.items() if s != "Reference"))
    for spec, t in result["timing"].items():
        print(f"timing {spec}: {t['ns_per_day']:.1f} ns/day ({t['steps']} steps, finite {t['finite']})")


if __name__ == "__main__":
    main()
