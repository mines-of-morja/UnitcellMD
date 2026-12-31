"""E12: the molecular stress of stress.c against the engine's logged atomic tensor, frame by frame, through OpenMM's forces.

    tools/oracle/.venv/bin/python check_split.py LIBSTRESS.so A1 FRAMES.npz > split_check.json      (FRAMES.npz from extract_frames.py)
Identity: V P_mol = V P_atomic - sum m v_rel v_rel - sum u F, u and v_rel relative to the molecule's centre, F the total force on each atom.
P_atomic is the log, F comes from OpenMM (tools/oracle), so nothing of stress.c is on that side. The LJ tail (isotropic) is only on the log's side.
"""

import ctypes
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "tools/oracle"))
import openmm as mm
import oracle as O
from openmm import unit

from stress_split import BAR, SYM, Box, frame

lib, a1, npz = ctypes.CDLL(sys.argv[1]), Path(sys.argv[2]), np.load(sys.argv[3])
res, systems = {}, {}
for key in sorted({k.rsplit("|", 1)[0] for k in npz.files}):
    run, step = key.split("|")
    pkg = a1 / f"packages/{run}.ucsys"
    b = Box(pkg)
    x, v, L = (
        npz[key + "|x"].astype(float),
        npz[key + "|v"].astype(float),
        float(npz[key + "|L"]),
    )
    log = json.loads(str(npz[key + "|log"]))
    s = O.molecular_system(O.load_topology(pkg), cutoff_nm=1.4, ewald_tolerance=1e-6)
    ctx = mm.Context(
        s,
        mm.VerletIntegrator(0.001),
        mm.Platform.getPlatformByName("CPU"),
        {"Threads": "2"},
    )
    ctx.setPeriodicBoxVectors(*(mm.Vec3(*r) for r in np.eye(3) * L))
    ctx.setPositions(x)
    F = (
        ctx.getState(getForces=True)
        .getForces(asNumpy=True)
        .value_in_unit(unit.kilojoule_per_mole / unit.nanometer)
    )
    y = x - x[b.head][b.mol]
    y -= L * np.round(y / L)
    u, w = y - b.com(y)[b.mol], v - b.com(v)[b.mol]
    c = (w * b.mass[:, None]).T @ w + u.T @ F
    ref = np.array(
        [
            log["pressure_" + "xyz"[i] + "xyz"[j] + "_bar"]
            - (c[i, j] + c[j, i]) / 2 * BAR / L**3
            for i, j in SYM
        ]
    )
    m, _, k = frame(lib, b, x, v, L)
    own = m.sum((0, 1)) + k.sum(0)
    tail = (ref - own)[:3].mean()
    d = ref - own - np.array([tail] * 3 + [0] * 3)
    res[key] = {
        "own_bar": own.round(1).tolist(),
        "from_log_and_openmm_bar": ref.round(1).tolist(),
        "isotropic_difference_bar": round(tail, 2),
        "largest_other_difference_bar": round(float(abs(d).max()), 2),
    }
print(json.dumps(res, indent=1))
