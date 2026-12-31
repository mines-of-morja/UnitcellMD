"""Where a start check differs: every force on its own, on two or more platforms, against the first one.

    python startcheck.py PACKAGE RUN_TOML PLATFORM[:PRECISION]... [--displaced | --reference DIR]      e.g. Reference HIP:double HIP:mixed

Prints per force the energy difference, the largest force error (kJ/mol/nm and relative to the largest total force) and the atom it is on,
and the PME parameters each platform really uses. --displaced: at the positions of
the start check instead of the minimized start. --reference: positions, energy and forces of the engine, as in the prototype.
"""

import json
import sys
import tomllib
from pathlib import Path

import numpy as np
import openmm as mm
from ladder import check_positions
from ucmd_bridge.drude import relax_drudes, start_positions
from ucmd_bridge.model import NonbondedSettings, build_system
from ucmd_bridge.package import load


def evaluate(system, cell, x, platform):
    name, _, precision = platform.partition(":")
    ctx = mm.Context(system, mm.VerletIntegrator(0.001), mm.Platform.getPlatformByName(name), {"Precision": precision} if precision else {})
    ctx.setPeriodicBoxVectors(*(mm.Vec3(*row) for row in np.asarray(cell)))
    ctx.setPositions(x)
    out = {}
    for g in [-1, *range(system.getNumForces())]:
        s = ctx.getState(getEnergy=True, getForces=True, groups=0xFFFFFFFF if g < 0 else 1 << g)
        out[g] = s.getPotentialEnergy()._value, np.asarray(s.getForces(asNumpy=True)._value)
    pme = [f.getPMEParametersInContext(ctx) for f in system.getForces() if isinstance(f, mm.NonbondedForce)]
    return out, pme


def main() -> None:
    args = sys.argv[1:]
    displaced = "--displaced" in args
    args = [a for a in args if a != "--displaced"]
    stored = None
    if "--reference" in args:
        i = args.index("--reference")
        stored = Path(args[i + 1])
        del args[i : i + 2]
    top = load(Path(args[0]))
    plan = tomllib.loads(Path(args[1]).read_text())
    system, _ = build_system(top, NonbondedSettings.from_provider(plan["providers"][0]))
    for i, f in enumerate(system.getForces()):
        f.setForceGroup(i)
    x, cell = np.asarray(top.positions_nm, dtype=float), top.cell_nm
    if stored:
        ref = json.loads((stored / "reference.json").read_text())
        x, cell = np.load(stored / "positions.npy"), ref["cell_nm"]
    elif top.drude is not None:
        x = relax_drudes(system, top, start_positions(top, x), "CPU", cell)
    if displaced:
        x = check_positions(top, plan["run"]["seed"])
    names = {-1: "total"} | {i: f"{i} {f.getName()}" for i, f in enumerate(system.getForces())}
    base = None
    for platform in args[2:]:
        got, pme = evaluate(system, cell, x, platform)
        print(f"== {platform}: E {got[-1][0]:.6f} kJ/mol, PME {pme}")
        if stored:
            f = np.load(stored / "forces.npy")
            print(f"   against the engine: energy {abs(got[-1][0] / ref['energy_kjmol'] - 1):.1e}, forces {abs(got[-1][1] - f).max() / abs(f).max():.1e}")
        if base is None:
            base = got
            continue
        biggest = abs(base[-1][1]).max()
        for g, name in names.items():
            d = abs(got[g][1] - base[g][1])
            atom = int(d.max(axis=1).argmax())
            print(f"   {name:28s} dE {got[g][0] - base[g][0]:+.2e}  max dF {d.max():.2e} ({d.max() / biggest:.1e}) on particle {atom} |F| {abs(base[g][1][atom]).max():.3g}")


main()
