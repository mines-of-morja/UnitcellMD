"""The two start packages of the pol-chain smoke study (README.md, "Packages").

    python make_packages.py BUILT.ucsys M1.ucsys OUT_DIR

- `r0_packed.ucsys`: the R0 box as the builder wrote it (Packmol, not minimized), unchanged.
- `r0_m1start.ucsys`: the same R0 package (topology, parameters, Drude sites), with the positions
  and the cell of an equilibrated M1 package of the same composition (the NPT-mean-volume packing
  of V-2 1x). `ucmd minimize` refuses Drude packages, so this is the way to a start without
  Packmol's close contacts. The atoms are matched per molecule type by element and bond graph
  (the two sources order PF6's atoms differently); the bond lengths are checked afterwards.

Needs numpy. A Drude package holds no Drude positions (system-package.md §5.4): the run relaxes
them at its start (run-config.md §2 `[drude]`).
"""

from __future__ import annotations

import argparse
import hashlib
import json
import shutil
from pathlib import Path

import numpy as np


def graph(mtype: dict) -> tuple[list[str], set[tuple[int, int]]]:
    elements = [a["element"] for a in mtype["atoms"]]
    bonds = {tuple(sorted(b["atoms"])) for b in mtype.get("bonds", [])}
    return elements, bonds


def match(target: dict, source: dict) -> list[int]:
    """perm with perm[i] = the source atom that plays target atom i (same element, same bonds)."""
    te, tb = graph(target)
    se, sb = graph(source)
    if sorted(te) != sorted(se) or len(tb) != len(sb):
        raise SystemExit("molecule types differ in atoms or bond count")
    n = len(te)
    perm: list[int] = []

    def ok(i: int, j: int) -> bool:
        if te[i] != se[j] or j in perm:
            return False
        for k, pk in enumerate(perm):  # bonds to the atoms already placed must agree
            if ((min(i, k), max(i, k)) in tb) != ((min(j, pk), max(j, pk)) in sb):
                return False
        return True

    def place(i: int) -> bool:
        if i == n:
            return True
        for j in range(n):
            if ok(i, j):
                perm.append(j)
                if place(i + 1):
                    return True
                perm.pop()
        return False

    if not place(0):
        raise SystemExit("no element- and bond-preserving match")
    return perm


def unwrap_bond(d: np.ndarray, cell: np.ndarray) -> np.ndarray:
    frac = d @ np.linalg.inv(cell)
    return (frac - np.round(frac)) @ cell


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("built", type=Path)
    ap.add_argument("m1", type=Path)
    ap.add_argument("out", type=Path)
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    packed = args.out / "r0_packed.ucsys"
    if not packed.exists():
        shutil.copytree(args.built, packed)
    r0 = json.loads((args.built / "system.json").read_text())
    m1 = json.loads((args.m1 / "system.json").read_text())
    if [(c["molecule_type"], c["count"]) for c in r0["components"]] != [
        (c["molecule_type"], c["count"]) for c in m1["components"]
    ]:
        raise SystemExit("the two packages differ in composition")
    x_m1 = np.load(args.m1 / "positions.npy")
    cell = np.asarray(m1["cell_nm"], dtype=float)
    x = np.empty_like(x_m1)
    worst = 0.0
    start = 0
    for comp in r0["components"]:
        t, s = r0["molecule_types"][comp["molecule_type"]], m1["molecule_types"][comp["molecule_type"]]
        perm = np.asarray(match(t, s))
        n = len(perm)
        for _ in range(comp["count"]):
            x[start : start + n] = x_m1[start + perm]
            for b in t.get("bonds", []):
                i, j = b["atoms"]
                r = np.linalg.norm(unwrap_bond(x[start + i] - x[start + j], cell))
                worst = max(worst, abs(r - b["params"]["r0_nm"]))
            start += n
    if worst > 0.02:
        raise SystemExit(f"a bond is {worst:.4f} nm off its r0: the match is wrong")
    out = args.out / "r0_m1start.ucsys"
    if out.exists():
        shutil.rmtree(out)
    shutil.copytree(args.built, out)
    np.save(out / "positions.npy", x)
    r0["cell_nm"] = cell.tolist()
    sha = hashlib.sha256((args.m1 / "system.json").read_bytes()).hexdigest()[:12]
    r0.setdefault("provenance", {})["notes"] = (
        f"positions and cell from {args.m1.name} (system.json sha256 {sha}), atoms matched by "
        f"element and bond graph (make_packages.py); largest bond deviation from r0 {worst:.4f} nm"
    )
    (out / "system.json").write_text(json.dumps(r0, indent=1))
    print(f"{out}: largest bond deviation from r0 {worst:.4f} nm, cell {cell[0][0]:.4f} nm")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
