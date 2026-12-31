"""Is the low mean temperature of the NPT runs the finite time step? Expected, written first: near a harmonic minimum BAOAB's end-of-step velocities
have <m v^2> = kT (1 - (w dt)^2/4); velocity Verlet with a thermostat on the total kinetic energy has kT_s (1 - (w dt)^2/6), so its target must be
lowered by 2/3 of that deficit for the slow modes to have T0. The mean of w^2 over all 3N modes is the trace of the mass-weighted Hessian / 3N,
here of the printed bonds and angles only (a lower bound: torsions and the liquid add a little).

    python3 check_step.py SOURCES A1 > step.json
"""

import json
import math
import sys
from pathlib import Path

import numpy as np

import printed_ff as P

ff = P.load(sys.argv[1])
a1 = Path(sys.argv[2])
doc = json.loads((a1 / "packages/nvt/T25_s1.ucsys/system.json").read_text())
tr = n3 = 0.0
for c in doc["components"]:
    m = ff[c["molecule_type"]]
    w = 1 / m.mass
    r0 = {frozenset(b[:2]): b[2] for b in m.bonds}
    t = sum(k * (w[i] + w[j]) for i, j, _, k in m.bonds)
    for i, j, k, th, kk in m.angles:
        a, b = r0[frozenset((i, j))], r0[frozenset((j, k))]
        t += kk * (
            w[i] / a**2
            + w[k] / b**2
            + w[j] * (1 / a**2 + 1 / b**2 - 2 * math.cos(th) / a / b)
        )
    tr += c["count"] * t
    n3 += c["count"] * 3 * len(m.mass)
w2 = tr / n3  # 1/ps^2
dt = 1e-3
out = {
    "mean_w2_dt2": w2 * dt**2,
    "langevin_deficit": w2 * dt**2 / 4,
    "verlet_lowering": w2 * dt**2 / 6,
    "runs": {},
}
for f in sorted(a1.glob("runs/npt/*/out/thermo.tsv")):
    d = np.loadtxt(f, usecols=6)
    T0 = {"T45": 318.15, "T25": 298.15, "T10": 283.15, "Tm5": 268.15, "Tm20": 253.15}[
        f.parts[-3].split("_")[0]
    ]
    out["runs"][f.parts[-3]] = round(1 - d[len(d) // 3 :].mean() / T0, 5)
out["target_lowering_used_in_nvt_gk"] = 1 - 294.6335023842812 / 298.15
print(json.dumps(out, indent=1))
