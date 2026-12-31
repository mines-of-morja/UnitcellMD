"""Molecule centres of a run, unwrapped by this script and not by the engine. Usage: centres.py TRAJ OUT.npz [STRIDE]

Each stored frame is first folded into the box, so that nothing of the stored unwrapping is used. Molecules are made whole by
minimum image from their first atom outwards (atom to atom in stored order), and the centres are followed from frame to frame by
minimum image. Written: centres (float64, nm), box edge, times, masses, species of each molecule, the largest step of a centre, and the
largest difference from the centres of the stored, unwrapped positions.
"""

import json
import sys

import h5py
import numpy as np


def whole(x: np.ndarray, first: np.ndarray, parent: np.ndarray, order: list[np.ndarray], box: np.ndarray) -> np.ndarray:
    """Positions folded into the box -> every atom next to its bonded parent (breadth first)."""
    x = x - box * np.floor(x / box)
    for level in order:
        d = x[level] - x[parent[level]]
        x[level] -= box * np.round(d / box)
    return x


def bond_tree(doc: dict, n: int) -> tuple[np.ndarray, list[np.ndarray]]:
    """Parent of every atom along the bonds, and the atoms by depth."""
    parent = np.full(n, -1)
    depth = np.zeros(n, int)
    base = 0
    types = doc["molecule_types"]
    for comp in doc["components"]:
        t = types[comp["molecule_type"]]
        na = len(t["atoms"])
        nb = [[] for _ in range(na)]
        for b in t.get("bonds", []):
            i, j = b["atoms"] if isinstance(b, dict) else b[:2]
            nb[i].append(j)
            nb[j].append(i)
        par, dep = np.full(na, -1), np.zeros(na, int)
        seen, todo = {0}, [0]
        while todo:
            i = todo.pop(0)
            for j in nb[i]:
                if j not in seen:
                    seen.add(j)
                    par[j], dep[j] = i, dep[i] + 1
                    todo.append(j)
        if len(seen) != na:
            raise ValueError(f"{comp['molecule_type']}: not connected by bonds")
        for _ in range(comp["count"]):
            parent[base : base + na] = np.where(par >= 0, par + base, -1)
            depth[base : base + na] = dep
            base += na
    if base != n:
        raise ValueError("atom count")
    return parent, [np.nonzero(depth == d)[0] for d in range(1, depth.max() + 1)]


def main() -> None:
    src, out = sys.argv[1], sys.argv[2]
    stride = int(sys.argv[3]) if len(sys.argv) > 3 else 1
    with h5py.File(src, "r") as fh:
        p = fh["particles/all"]
        doc = json.loads(fh["parameters/ucmd/system_json"][()])
        m, mol = p["mass"][()], p["molecule_index"][()]
        n_mol = mol.max() + 1
        mass = np.bincount(mol, weights=m)
        first = np.r_[0, np.nonzero(np.diff(mol))[0] + 1]
        parent, order = bond_tree(doc, len(m))
        names = np.concatenate([[c["molecule_type"]] * c["count"] for c in doc["components"]])
        pos, t = p["position/value"], p["position/time"][()][::stride]
        edges = p["box/edges/value"]
        n = len(t)
        r = np.empty((n, n_mol, 3))
        box0 = np.diag(edges[0]).astype(float)
        step_max = diff_max = 0.0

        def com(x: np.ndarray) -> np.ndarray:
            return np.stack([np.bincount(mol, weights=m * x[:, a]) for a in range(3)], axis=1) / mass[:, None]

        for k in range(n):
            raw = pos[k * stride].astype(float)
            box = np.diag(edges[min(k * stride, len(edges) - 1)]).astype(float)
            c = com(whole(raw, first, parent, order, box))
            if k:
                d = c - r[k - 1]
                d -= box * np.round(d / box)
                c = r[k - 1] + d
                step_max = max(step_max, float(np.sqrt((d**2).sum(1)).max()))
            r[k] = c
            s = com(raw)
            if k == 0:
                ref = s - c
            diff_max = max(diff_max, float(np.abs(s - c - ref).max()))
    np.savez(out, r=r, box=box0, box_last=box, t=t, mass=mass, names=names, step_max=step_max, diff_max=diff_max)
    print(src.split("/runs/")[-1], n, "frames, largest step of a centre", round(step_max, 4), "nm; against the stored unwrapping",
          f"{diff_max:.2e} nm; box change {np.abs(box - box0).max():.1e}")  # fmt: skip


if __name__ == "__main__":
    main()
