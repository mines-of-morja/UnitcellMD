"""Apply README §9 to the half-step run: python half_step_reading.py OUT_DIR [--skip-ps 500]. Writes OUT_DIR/result.json."""

import argparse
import json
from pathlib import Path

import h5py
import numpy as np

from motion import block_mean, temperatures

TARGET = 298.15


def reading(offset: float) -> str:
    if offset < -2.2:
        return "not foreseen: the centres are too cold; look at the run"
    if offset <= 2.2:
        return "time step: the centres come close to the target at 0.5 fs"
    if offset >= 4.0:
        return "heat flow: the centres stay too warm at 0.5 fs"
    return "undecided: extend the run once, to 10 ns"


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("out", type=Path)
    ap.add_argument("--skip-ps", type=float, default=500.0)
    a = ap.parse_args()
    with h5py.File(a.out / "out/trajectory.h5") as f:
        g = f["particles/all"]
        m, mol, t = g["mass"][()], g["molecule_index"][()].astype(int), g["velocity/time"][()]
        keep = np.flatnonzero(t > a.skip_ps)
        r = [
            temperatures(g["position/value"][k].astype(float), g["velocity/value"][k].astype(float), m, mol, True)
            for k in keep
        ]
    res = {"frames": len(r), "last_ps": float(t[-1])}
    res |= {k: dict(zip(("mean", "se"), block_mean(np.array([q[k] for q in r])), strict=True)) for k in r[0]}
    lines = (a.out / "out/thermo.tsv").read_text().splitlines()
    names = [x for x in lines if x.startswith("#")][-1].lstrip("# ").split("\t")
    d = np.array([x.split("\t") for x in lines if x and not x.startswith("#")], dtype=float)
    d = d[d[:, 1] > a.skip_ps]
    res["drift_kjmol_ps"] = float(np.polyfit(d[:, 1], d[:, names.index("conserved_energy_kjmol")], 1)[0])
    u = d[:, names.index("potential_kjmol")] / (int(mol.max()) + 1)
    res["potential_kjmol_per_molecule"] = dict(zip(("mean", "se"), block_mean(u), strict=True))
    off = res["centres_K"]["mean"] - TARGET
    res |= {"centres_minus_target_K": off, "reading": reading(off)}
    (a.out / "result.json").write_text(json.dumps(res, indent=1) + "\n")
    print(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
