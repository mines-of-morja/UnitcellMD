"""Expected kinetic temperatures at 1 fs from the FORCES alone (no velocity is read).

Velocity Verlet samples a shadow Hamiltonian at T*. For a mode of angular frequency w the on-step
kinetic temperature is T* (1 - w^2 dt^2/6), the half-step one T* (1 + w^2 dt^2/12), to O(dt^2)
(ADR 0020). With w^2 kT = <F^2>/m, any set of n directions has
    T_on = T* - (2/3) D,   T_half = T* + (1/3) D,   D = dt^2 <sum F^2/m> / (4 n k).
D is computed here per element, per molecule kind and per kind of motion from the stored forces of
the `dthalf` runs. usage: expect.py ROOT_OF_DTHALF OUT.json
"""

import sys
from pathlib import Path

import h5py

from velo import KB, System, dump, split

DT = 1e-3
out = {}
for f in sorted(Path(sys.argv[1]).glob("*/out/trajectory.h5")):
    with h5py.File(f) as h:
        s = System(h)
        frames = slice(50, None, 5)  # 5 ps skipped, one frame every 0.5 ps
        x = h["particles/all/position/value"][frames].astype(float)
        F = h["particles/all/force/value"][frames].astype(float)
        T0 = None
        for line in str(h["parameters/ucmd/run_config_toml"][()].decode()).splitlines():
            if line.startswith("temperature_K"):
                T0 = float(line.split("=")[1])
    a = F / s.m[None, :, None]
    _, _, cen, rot, inn = split(s, x, a)
    c = DT**2 / (4 * KB)
    n3 = 3 * s.nat
    r = {
        "T0_K": T0,
        "frames": len(x),
        "all": c * (cen + rot + inn).sum() / (len(x) * (n3.sum() - 3)),
    }
    r["element"] = {
        e: c * (s.m[None, s.el == e] * (a[:, s.el == e] ** 2).sum(-1)).mean() / 3 for e in sorted(set(s.el))}  # fmt: skip
    for key, val, dof in (("centre", cen, 0 * n3 + 3), ("rotation", rot, 0 * n3 + 3),
                          ("internal", inn, n3 - 6)):  # fmt: skip
        r[key] = {
            n: c * val[:, s.name == n].mean() / dof[s.name == n][0]
            for n in s.species if key == "centre" or n != "Li"}  # fmt: skip
    out[f.parent.parent.name] = r
    print(f.parent.parent.name, {k: (round(v, 3) if not isinstance(v, dict) else {a: round(float(b), 3) for a, b in v.items()}) for k, v in r.items()})  # fmt: skip
dump(sys.argv[2], out)
