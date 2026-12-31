"""Molecule centres of one run for `transverse.py` of studies/2026-12-31_velcheck-transport: python centres_npz.py PACKAGE RUN_DIR OUT.npz"""

import json
import sys
from pathlib import Path

import numpy as np

EMC_AMU = 104.105


def convert(package: Path, run: Path, out: Path) -> None:
    cell = np.array(json.loads((package / "system.json").read_text())["cell_nm"], float)
    box = np.diag(cell) if cell.ndim == 2 else cell
    r = np.fromfile(run / "centres.f64").reshape(-1, 200, 3)
    if abs(np.diff(r, axis=0)).max() > box.min() / 2:
        raise ValueError("a centre jumps by more than half the box: not unwrapped")
    np.savez(out, r=r, mass=np.full(200, EMC_AMU), box=box, box_last=box, t=np.arange(1.0, len(r) + 1))


if __name__ == "__main__":
    convert(*map(Path, sys.argv[1:4]))
