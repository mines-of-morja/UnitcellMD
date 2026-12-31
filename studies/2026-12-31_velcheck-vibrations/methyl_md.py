"""Part 7: how often the methyl groups turn. Dense run, every 50 fs from 10 ps on, core-state counting of the three wells.

methyl_md.py trajectory.h5 OUT.json
"""

import json
import sys
from pathlib import Path

import h5py
import numpy as np

from conformers_md import dihedral
from equip import molecules

ROTORS = {("DMC", "O-CH3"): [(6, 5, 1, 0), (9, 4, 3, 0)], ("EMC", "O-CH3"): [(12, 4, 3, 0)], ("EMC", "C-CH3"): [(7, 6, 5, 1)]}
with h5py.File(sys.argv[1]) as h:
    g = h["particles/all"]
    m = g["mass"][:]
    el = np.array(["H" if q < 2 else "Li" if q < 8 else "C" if q < 13 else "O" if q < 17 else "F" if q < 20 else "P" for q in m])
    mol = molecules(g, el)
    x = {f: g["position/value"][f] for f in range(5000, 30001, 25)}
res = {}
for (sp, name), lists in ROTORS.items():
    n = t = 0
    for a in lists:
        idx = mol[sp][:, None] + np.array(a)
        p = np.array([dihedral(np.moveaxis(q[idx].astype(float), 1, 0)) for q in x.values()])  # (frames, molecules)
        well = np.round((p - 60) / 120)  # wells at 60, 180, -60
        off = np.abs(p - 60 - 120 * well)
        s = np.where(off < 30, well % 3, -1).astype(int)
        for f in range(1, len(s)):
            s[f] = np.where(s[f] < 0, s[f - 1], s[f])
        ok = s[0] >= 0
        n += int((s[1:, ok] != s[:-1, ok]).sum())
        t += ok.sum() * 0.05 * (len(s) - 1)
    res[f"{sp} {name}"] = {"jumps": n, "molecule_ps": float(t), "ps_per_jump": float(t / n)}
    print(sp, name, res[f"{sp} {name}"])
Path(sys.argv[2]).write_text(json.dumps(res))
