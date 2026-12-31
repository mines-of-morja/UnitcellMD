"""E5: harmonic frequencies of the isolated molecule, B3LYP/def2-SVP (Psi4), as a level reference for the mode assignment.

    psi4 container:  python qm_modes.py a_modes.json SPECIES OUT_DIR [THREADS]

Start: way A's minimum. The point is the assignment and the rough level (scaled by nothing here); B3LYP harmonic frequencies with a small
basis are typically a few per cent above measured fundamentals.
"""

import json
import sys
import time
from pathlib import Path

import numpy as np
import psi4

SYMBOL = {"OS": "O", "CT": "C", "CW": "C", "HC": "H", "HA": "H"}


def main() -> int:
    a, name, out = sys.argv[1:4]
    from modes import MOLECULES

    psi4.set_num_threads(int(sys.argv[4]) if len(sys.argv) > 4 else 2)
    psi4.set_memory("3 GB")
    psi4.core.set_output_file(f"{out}/qm_{name}.out", False)
    kinds = [q[0] for q in MOLECULES[name]["atoms"]]
    x = np.array(json.loads(Path(a).read_text())["molecules"][name]["x_A"])  # symmetric to 1e-6 A, so Psi4 finds the point group
    if name == "EC":  # the force field's ring is planar, the real one is twisted (C2): start off the saddle point
        nz = np.cross(x[2] - x[1], x[5] - x[1])
        nz /= np.linalg.norm(nz)
        x[[3, 6, 7]] += 0.2 * nz
        x[[4, 8, 9]] -= 0.2 * nz
    charge = -1 if name == "PF6" else 0
    lines = [f"{charge} 1"] + [f"{SYMBOL.get(k, k)} {p[0]:.8f} {p[1]:.8f} {p[2]:.8f}" for k, p in zip(kinds, x)]
    mol = psi4.geometry("\n".join(lines))
    mol.symmetrize(1e-3)
    print(name, "point group", mol.schoenflies_symbol(), flush=True)
    psi4.set_options({"basis": "def2-svp", "scf_type": "df", "g_convergence": "gau"})
    t0 = time.time()
    psi4.optimize("b3lyp", molecule=mol)
    t1 = time.time()
    print(name, "optimised in %.0f s" % (t1 - t0), flush=True)
    _, wfn = psi4.frequency("b3lyp", molecule=mol, return_wfn=True)
    va = wfn.frequency_analysis
    nu = np.asarray(va["omega"].data)
    keep = np.asarray(va["TRV"].data) == "V"
    print(name, "hessian in %.0f s" % (time.time() - t1), np.round(nu.real[keep], 1), flush=True)
    Path(f"{out}/qm_{name}.json").write_text(json.dumps({"level": "B3LYP/def2-SVP", "psi4": psi4.__version__, "x_A": (wfn.molecule().geometry().np * 0.529177210903).tolist(),
               "nu_cm1": [float(q.real - abs(q.imag)) for q in nu[keep]], "ir_km_mol": np.asarray(va["IR_intensity"].data)[keep].real.tolist(),
               "q_mw": np.asarray(va["q"].data).real[:, keep].T.round(6).tolist()}))  # fmt: skip
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
