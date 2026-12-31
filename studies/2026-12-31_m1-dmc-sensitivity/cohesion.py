"""Intermolecular energy per molecule of one arm, on frames of its own runs: LJ (with the tail) and Coulomb (PME).

    HDF5_USE_FILE_LOCKING=FALSE ucmd-engine/bridge/.venv/bin/python cohesion.py ARM_DATA [--skip-ps 500] [--every-ps 250]

ARM_DATA: the arm's folder with packages/nvt.ucsys and runs/nvt/s1..s3. Writes ARM_DATA/cohesion.json; the error is the
spread of the three runs. The energy routine is that of 2026-12-31_velcheck-causes/dmc_models.py, which reproduces cohesion
step 0 for M1. Every pair inside a molecule is left out, so torsions and conformers do not enter. CPU, 2 threads.
"""

import argparse
import json
import sys
from pathlib import Path

import h5py
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "2026-12-31_velcheck-causes"))
import dmc_models as dm


def frames(path, skip_ps, every_ps, n_mol):
    with h5py.File(path, "r") as fh:
        g = fh["particles/all"]
        t = g["position/time"][()]
        want = np.arange(skip_ps, t[-1] - t[0] + 1e-9, every_ps) if every_ps else t - t[0]
        for i in sorted({int(np.argmin(abs(t - t[0] - w))) for w in want}):
            box = np.array(g["box/edges/value"][i], dtype=float)
            box = np.diag(box) if box.ndim == 2 else box
            x = g["position/value"][i].astype(float).reshape(n_mol, -1, 3)
            yield (x - box * np.round((x - x[:, :1]) / box)).reshape(-1, 3), box


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("data", type=Path)
    ap.add_argument("--skip-ps", type=float, default=500.0)
    ap.add_argument("--every-ps", type=float, default=250.0, help="0: every frame")
    a = ap.parse_args()
    doc = json.loads((a.data / "packages/nvt.ucsys/system.json").read_text())
    (mol,), (comp,) = doc["molecule_types"].values(), doc["components"]
    n_mol, types = comp["count"], doc["forcefield"]["atom_types"]
    assert doc["forcefield"]["combination_rule"] == "geometric", doc["forcefield"]["combination_rule"]
    sig = np.array([types[x["type"]]["sigma_nm"] for x in mol["atoms"]])
    eps = np.array([types[x["type"]]["epsilon_kjmol"] for x in mol["atoms"]])
    q = np.array([x["charge_e"] for x in mol["atoms"]])
    c6, c12 = dm.sums(sig, eps, "geometric")
    ctx, runs = {}, []
    for r in (1, 2, 3):
        u = []
        path = a.data / f"runs/nvt/s{r}/out/trajectory.h5"
        for x, box in frames(path, a.skip_ps, a.every_ps, n_mol):
            for kind in ("lj", "coulomb"):
                if kind not in ctx:
                    ctx[kind] = dm.context(sig, eps, q, "geometric", n_mol, box, kind == "coulomb")
            lj = dm.energy(ctx["lj"], x, box) / n_mol + dm.tail(c6, c12, n_mol, box.prod())
            u.append((lj, dm.energy(ctx["coulomb"], x, box) / n_mol))
        runs.append(np.mean(u, axis=0))
    runs = np.array(runs)
    total = runs.sum(axis=1)
    row = {
        kind: [float(v.mean()), float(v.std(ddof=1) / np.sqrt(3))]
        for kind, v in (("lj", runs[:, 0]), ("coulomb", runs[:, 1]), ("total", total))
    }
    out = {"u_kJ_mol": row, "frames_per_run": len(u)}
    (a.data / "cohesion.json").write_text(json.dumps(out, indent=1) + "\n")
    print(json.dumps(out))
    return 0


if __name__ == "__main__":
    sys.exit(main())
