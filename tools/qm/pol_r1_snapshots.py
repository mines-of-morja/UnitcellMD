"""Liquid snapshots for the POL-R1 descriptors (design docs/design/POL-R1-qm-inputs.md §2.4, R1-M2).

    ucmd-analysis/.venv/bin/python tools/qm/pol_r1_snapshots.py --run studies/S/runs/R/T \
        --molecule-type EC --species EC [--n 10] --out tools/qm/r1_inputs/snapshots/EC.json

Picks `n` frames evenly spread over the second half of an existing trajectory (H5MD, spec 0.1)
and, in each, one molecule of the given molecule type (index (frame · 7919) mod count, so the
choice is fixed and recorded). The molecule is made whole by minimum image to its first atom,
converted to Å and written in the atom order of tools/qm/r1_inputs/<species>.json (matched by
atom name, which the builder keeps from the template). The snapshots carry the old fixed-charge
model's geometry (OPLS-AA bonded terms): a model input to a QM descriptor, stated in the
provenance (design §2.4). Needs h5py (the ucmd-analysis venv).
"""

from __future__ import annotations

import argparse
import hashlib
import json
import tomllib
from pathlib import Path

import h5py
import numpy as np

HERE = Path(__file__).resolve().parent
PRIME = 7919


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--run", type=Path, required=True, help="run directory with run.toml and out/")
    ap.add_argument("--molecule-type", required=True)
    ap.add_argument("--species", required=True)
    ap.add_argument("--n", type=int, default=10)
    ap.add_argument("--out", type=Path, required=True)
    a = ap.parse_args()
    run = tomllib.loads((a.run / "run.toml").read_text())
    pkg = (a.run / run["system"]).resolve()
    sysdoc = (pkg / "system.json").read_bytes()
    doc = json.loads(sysdoc)
    inp = json.loads((HERE / "r1_inputs" / f"{a.species}.json").read_text())
    start, count, mt = 0, None, None
    for comp in doc["components"]:
        t = doc["molecule_types"][comp["molecule_type"]]
        if comp["molecule_type"] == a.molecule_type:
            count, mt = comp["count"], t
            break
        start += comp["count"] * len(t["atoms"])
    if mt is None:
        raise SystemExit(f"no molecule type {a.molecule_type} in {pkg}")
    names = [x["name"] for x in mt["atoms"]]
    if sorted(names) != sorted(inp["names"]):
        raise SystemExit(f"atom names {names} differ from r1_inputs {inp['names']}")
    order = [names.index(n) for n in inp["names"]]
    nat = len(names)
    with h5py.File(a.run / "out" / "trajectory.h5", "r") as f:
        pos = f["particles/all/position/value"]
        steps = f["particles/all/position/step"][:]
        times = f["particles/all/position/time"][:]
        edges = f["particles/all/box/edges/value"]
        nf = pos.shape[0]
        frames = np.linspace(nf // 2, nf - 1, a.n).round().astype(int)
        snaps = []
        for k, fr in enumerate(frames):
            mol = int(fr * PRIME % count)
            i0 = start + mol * nat
            x = np.asarray(pos[fr, i0 : i0 + nat], float)
            box = np.asarray(edges[min(fr, edges.shape[0] - 1)], float)
            if np.count_nonzero(box - np.diag(np.diag(box))):
                raise SystemExit("only orthorhombic boxes are handled")
            L = np.diag(box)
            d = x - x[0]
            x = (x[0] + d - L * np.round(d / L)) * 10.0
            x = x[order] - x[order].mean(axis=0)
            snaps.append({"id": f"{k:02d}", "xyz_angstrom": x.round(6).tolist(),
                          "origin": {"frame": int(fr), "step": int(steps[fr]), "time_ps": float(times[fr]),
                                     "molecule": mol}})  # fmt: skip
    out = {"species": a.species, "source": {
        "run": str(a.run).split("studies/", 1)[-1], "molecule_type": a.molecule_type,
        "system_json_sha256": hashlib.sha256(sysdoc).hexdigest(),
        "temperature_K": run.get("thermostat", {}).get("temperature_K"),
        "note": "fixed-charge model geometry (OPLS-AA bonded terms); design §2.4"}, "snapshots": snaps}  # fmt: skip
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(json.dumps(out, indent=1) + "\n")
    print(a.out, len(snaps), "snapshots")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
