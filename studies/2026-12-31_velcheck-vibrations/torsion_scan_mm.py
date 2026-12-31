"""Part 7: relaxed torsion scans of the package's DMC and EMC in the gas phase (OpenMM), with the part of every energy term.

    torsion_scan_mm.py REPO PACKAGE.ucsys b_modes.json OUT.json          (tools/oracle/.venv)

The torsion is held with a stiff harmonic term (1e5 kJ/mol/rad^2, not counted in the energy); everything else relaxes. Scan forward and
backward, the lower energy of the two is kept.
"""

from __future__ import annotations

import json
import sys
import tempfile
from pathlib import Path

import numpy as np
import openmm as mm

from package_modes import one_molecule

SCANS = {  # molecule, torsion, start conformer (minimum of way B nearest to it), grid
    "DMC C-O-C=O (cis 0, trans 180)": ("DMC", (4, 3, 0, 2), 0),
    "EMC methyl C-O-C=O": ("EMC", (4, 3, 0, 2), 0),
    "EMC ethyl C-O-C=O": ("EMC", (5, 1, 0, 2), 0),
    "EMC ethyl C-C-O-C (anti 180)": ("EMC", (6, 5, 1, 0), 0),
    "DMC methyl H-C-O-C": ("DMC", (9, 4, 3, 0), 0),
    "EMC ethyl CH3 H-C-C-O": ("EMC", (7, 6, 5, 1), 0),
}
GRID = np.arange(0, 181, 5)


def phi(x):
    b1, b2, b3 = x[1] - x[0], x[2] - x[1], x[3] - x[2]
    n1, n2 = np.cross(b1, b2), np.cross(b2, b3)
    return np.degrees(np.arctan2(np.linalg.norm(b2) * b1 @ n2, n1 @ n2))


def main() -> int:
    repo, pkg, bjson, out = map(Path, sys.argv[1:5])
    sys.path.insert(0, str(repo / "tools/oracle"))
    import oracle

    doc, b, res = json.loads((pkg / "system.json").read_text()), json.loads(bjson.read_text())["species"], {}
    for title, (sp, atoms, start) in SCANS.items():
        x0 = np.array(b[sp]["conformers"][start]["x_nm"])
        with tempfile.TemporaryDirectory() as tmp:
            one_molecule(doc, sp, x0, Path(tmp) / "m")
            top = oracle.load_topology(Path(tmp) / "m")
        system = oracle.molecular_system(top)
        hold = mm.CustomTorsionForce("0.5*kh*d^2; d = min(abs(theta-t0), 6.283185307179586-abs(theta-t0))")
        hold.addGlobalParameter("kh", 1e5)
        hold.addGlobalParameter("t0", 0.0)
        hold.addTorsion(*atoms, [])
        hold.setForceGroup(9)
        system.addForce(hold)
        ctx = mm.Context(system, mm.VerletIntegrator(0.001), mm.Platform.getPlatformByName("Reference"))

        def terms(ctx=ctx):
            e = {n: ctx.getState(getEnergy=True, groups={g}).getPotentialEnergy()._value for g, n in oracle.TERMS.items()}
            return sum(e.values()), e

        best = {}
        here = abs(phi(x0[list(atoms)]))
        order = sorted(GRID, key=lambda q: abs(q - here))
        x = x0
        path = [q for q in GRID[::-1] if q <= order[0]] + list(GRID) + list(GRID[::-1])
        for q in path:
            ctx.setParameter("t0", float(np.radians(q)))
            ctx.setPositions(x)
            mm.LocalEnergyMinimizer.minimize(ctx, 0.01, 5000)
            x = np.asarray(ctx.getState(getPositions=True).getPositions(asNumpy=True)._value)
            e, part = terms()
            if q not in best or e < best[q][0]:
                best[int(q)] = (e, part, abs(phi(x[list(atoms)])))
        e0 = min(v[0] for v in best.values())
        k0 = min(best, key=lambda q: best[q][0])
        res[title] = {"phi_deg": sorted(best), "E_kjmol": [round(best[q][0] - e0, 3) for q in sorted(best)],
                      "terms_rel_to_minimum": {n: [round(best[q][1][n] - best[k0][1][n], 3) for q in sorted(best)] for n in best[k0][1]}}  # fmt: skip
        print(title, "min at", k0, " E every 15 deg:", [round(best[q][0] - e0, 1) for q in sorted(best) if q % 15 == 0])
    out.write_text(json.dumps(res))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
