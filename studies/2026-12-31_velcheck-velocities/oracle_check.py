"""Recorded pressure and forces against an independent route (tools/oracle: plain OpenMM, double
precision, CPU; none of the engine's or the bridge's code).

usage: oracle_check.py pressure ORACLE_DIR RUN_DIR PACKAGE OUT.json PS...
       oracle_check.py force    ORACLE_DIR RUN_DIR PACKAGE OUT.json PS...

pressure: P = sum(M V^2)/(3V) - dU/dV, where dV scales the molecule centres and the box (0.1 %) and U
is the truncated energy plus the LJ tail; against `pressure_bar` of thermo.tsv at the same step.
force: total force on each molecule against M dV/dt, V from the stored velocities two frames (dense
run: 2 fs) before and after. Tests force, mass and time axis together.
"""

import json
import sys
from pathlib import Path

import h5py
import numpy as np

from velo import BAR, KB, System, dump

mode, oracle_dir, run, package, out = sys.argv[1:6]
sys.path.insert(0, oracle_dir)
import openmm as mm
import oracle
from openmm import unit

CUT = 1.4  # run.toml
h = h5py.File(Path(run) / "out/trajectory.h5")
el = json.loads(h["parameters/ucmd/backend"].attrs["electrostatics"])
top = oracle.load_topology(package)
s = System(h)
assert np.abs(np.asarray(top.masses_amu) - s.file_mass).max() == 0
system = oracle.molecular_system(
    top, cutoff_nm=CUT, pme_parameters=(el["alpha_per_nm"], *el["pme_grid"])
)
ctx = mm.Context(system, mm.VerletIntegrator(1e-3), mm.Platform.getPlatformByName("Reference"))
p = h["particles/all"]
t = p["position/time"][:]
kjnm = unit.kilojoule_per_mole / unit.nanometer


def put(x, box):
    ctx.setPeriodicBoxVectors(*(mm.Vec3(*r) for r in box))
    ctx.setPositions(x)


def energy(x, box):
    put(x, box)
    return ctx.getState(getEnergy=True).getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)


def frame(i):
    return p["position/value"][i].astype(float), p["box/edges/value"][i].astype(float)


rows = []
if mode == "pressure":
    thermo = np.loadtxt(Path(run) / "out/thermo.tsv")
    for ps in map(float, sys.argv[6:]):
        i = int(np.argmin(np.abs(t - ps)))
        x, box = frame(i)
        V = s.com(p["velocity/value"][i].astype(float)[None])[0]
        X = s.com(x[None])[0]
        vol = np.linalg.det(box)
        pkg = oracle.Package(top.name, x, box, top.masses_amu, top.charges_e, top.sigma_nm,
                             top.epsilon_kjmol, top.combination_rule, top.pairs)  # fmt: skip
        tail = oracle.lj_dispersion_correction_types(pkg, CUT)
        e = []
        for f in (1.001, 0.999):
            lam = f ** (1 / 3)
            e.append(energy(x + ((lam - 1) * X)[s.mol], box * lam))
        kin = (s.M * (V**2).sum(1)).sum() / (3 * vol) * BAR
        vir = -(e[0] - e[1]) / (0.002 * vol) * BAR
        row = thermo[int(np.argmin(np.abs(thermo[:, 1] - t[i])))]
        e0 = energy(x, box) + tail
        rows.append({"time_ps": float(t[i]), "kinetic_bar": float(kin), "minus_dUdV_bar": float(vir),
                     "tail_bar": float(tail / vol * BAR), "sum_bar": float(kin + vir + tail / vol * BAR),
                     "recorded_bar": float(row[7]), "energy": float(e0), "recorded_energy": float(row[2])})  # fmt: skip
        print(rows[-1], flush=True)
else:
    for ps in map(float, sys.argv[6:]):
        i = int(np.argmin(np.abs(t - ps)))
        put(*frame(i))
        F = ctx.getState(getForces=True).getForces(asNumpy=True).value_in_unit(kjnm)
        Fm = s.sum(np.asarray(F)[None])[0]
        v = s.com(p["velocity/value"][i - 1 : i + 2].astype(float))
        A = (v[2] - v[0]) / (t[i + 1] - t[i - 1])
        r = {"time_ps": float(t[i])}
        for n in s.species:
            w = s.name == n
            a, b = (s.M[w, None] * A[w]).ravel(), Fm[w].ravel()
            r[n] = [float((a * b).sum()), float((b * b).sum()), float(np.corrcoef(a, b)[0, 1])]
        rows.append(r)
        print({n: (round(v[0] / v[1], 5), round(v[2], 5)) for n, v in r.items() if n != "time_ps"}, flush=True)  # fmt: skip
dump(out, {"run": Path(run).name, "kT_kjmol": KB * 298.15, "rows": rows})
