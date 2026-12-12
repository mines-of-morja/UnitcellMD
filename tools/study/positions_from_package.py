"""A system package with the positions and cell of another package of the same atoms.

    python positions_from_package.py SOURCE.ucsys TARGET.ucsys OUT.ucsys --note TEXT

OUT is a copy of TARGET (its model: charges, Lennard-Jones, Drude sites) with the positions and
the cell of SOURCE. The two must have the same components and, atom by atom in canonical order,
the same names, elements and masses; anything else is refused.

Use (C0, studies/2026-12-12_pol-c0-neat-r0): no engine minimizes a package with Drude particles,
so the packed box is minimized as its fixed-charge twin (the same recipe with another source,
hence the same packing and the same bonded terms), and the polarizable package starts from those
positions. Velocities are not copied. Needs numpy; not used by ucmd_study.py itself.
"""

from __future__ import annotations

import argparse
import json
import shutil
from pathlib import Path

import numpy as np


def _atoms(doc: dict) -> list[tuple[str, str, float]]:
    """(name, element, mass) of every atom in canonical order."""
    types = doc["molecule_types"]
    return [
        (a["name"], a.get("element", ""), float(a["mass_amu"]))
        for c in doc["components"]
        for _ in range(c["count"])
        for a in types[c["molecule_type"]]["atoms"]
    ]


def positions_from_package(source: Path, target: Path, out: Path, note: str) -> Path:
    src = json.loads((source / "system.json").read_text())
    dst = json.loads((target / "system.json").read_text())
    if src["components"] != dst["components"]:
        raise ValueError(f"components differ: {src['components']} and {dst['components']}")
    for k, (a, b) in enumerate(zip(_atoms(src), _atoms(dst), strict=True)):
        if a != b:
            raise ValueError(f"atom {k} differs: {a} in {source}, {b} in {target}")
    x = np.load(source / "positions.npy")
    if x.shape != (len(_atoms(dst)), 3):
        raise ValueError(f"{source}/positions.npy has shape {x.shape}")
    shutil.copytree(target, out)
    (out / "velocities.npy").unlink(missing_ok=True)
    np.save(out / "positions.npy", x)
    dst["cell_nm"] = src["cell_nm"]
    prov = dst.setdefault("provenance", {})
    prov["notes"] = (prov.get("notes", "") + " " if prov.get("notes") else "") + (
        f"positions and cell from {source.name}: {note}"
    )
    (out / "system.json").write_text(json.dumps(dst, indent=1))
    return out


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("source", type=Path)
    ap.add_argument("target", type=Path)
    ap.add_argument("out", type=Path)
    ap.add_argument("--note", required=True, help="why, recorded in provenance.notes")
    args = ap.parse_args()
    out = positions_from_package(args.source, args.target, args.out, args.note)
    print(f"{out}: positions and cell of {args.source}, model of {args.target}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
