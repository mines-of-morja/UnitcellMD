"""C6 and C8 between the atoms of two like molecules from D3, and D3(BJ) dispersion of the stored SAPT pairs. Inside ucmd-psi4:1.9.1-d3.

python d3_c6.py RUNS_DIR OUT.json
"""

import json
import sys
from pathlib import Path

import numpy as np
from dftd3.interface import DispersionModel, RationalDampingParam

BOHR, HARTREE = 18.897261246257702, 2625.4996394799
Z = {"H": 1, "C": 6, "O": 8}
PAIRS = {
    "EMC": "2026-12-21_m1-emc-pairs-qm/pairs.json",
    "DMC": "2026-12-22_m1-dmc-ec-pairs/pairs_dmc.json",
    "EC": "2026-12-22_m1-dmc-ec-pairs/pairs_ec.json",
}


def between(elements, a, b, damping):
    """Dispersion between every atom of a and every atom of b, hartree."""
    model = DispersionModel(np.array([Z[e] for e in elements] * 2), np.vstack([a, b]) * BOHR)
    model.set_realspace_cutoff(1e4, 1e4, 1e4)
    return 2 * model.get_pairwise_dispersion(damping)["additive pairwise energy"][: len(a), len(a) :]


only6 = RationalDampingParam(s6=1.0, s8=0.0, s9=0.0, a1=0.0, a2=0.0)
only8 = RationalDampingParam(s6=0.0, s8=1.0, s9=0.0, a1=0.0, a2=0.0)
hf = RationalDampingParam(method="hf", atm=False)
out = {}
for species, name in PAIRS.items():
    c6, c8, disp = [], [], {}
    for p in json.loads(Path(sys.argv[1], name).read_text()):
        a, b, el = np.array(p["a_nm"]), np.array(p["b_nm"]), p["elements"]
        disp[p["id"]] = float(between(el, a, b, hf).sum() * HARTREE)
        far = a + np.array([3.0, 0, 0])
        r = np.linalg.norm(a[:, None] - far[None], axis=-1) * BOHR
        c6.append(-between(el, a, far, only6) * r**6)
        c8.append(-between(el, a, far, only8) * r**8)
    out[species] = {"elements": el, "C6_au": np.mean(c6, 0).tolist(), "C8_au": np.mean(c8, 0).tolist(), "pairs_d3bj_kjmol": disp}
Path(sys.argv[2]).write_text(json.dumps(out) + "\n")
