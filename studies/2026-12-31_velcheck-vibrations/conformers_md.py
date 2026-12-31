"""Part 7: conformers of DMC and EMC in the 30 ns production runs, their exchange, and how the ethyl group turns.

    conformers_md.py OUT.json trajectory.h5            (one run per call; every frame, 2 ps apart, 1 ns skipped)

- ester torsion phi = CT-OS-C=O: cis |phi| < 60, trans |phi| > 120, between: keeps its last state (core-state counting)
- ethyl torsion C-C-O-C of EMC: anti |phi| > 140, gauche 40 < |phi| < 100, last state kept in between
Transitions faster than 2 ps are missed.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import h5py
import numpy as np

from equip import molecules

ESTER = {"DMC": {"methyl a": (5, 1, 0, 2), "methyl b": (4, 3, 0, 2)}, "EMC": {"methyl": (4, 3, 0, 2), "ethyl": (5, 1, 0, 2)}}
ETHYL = (6, 5, 1, 0)


def dihedral(x):
    b1, b2, b3 = x[1] - x[0], x[2] - x[1], x[3] - x[2]
    n1, n2 = np.cross(b1, b2), np.cross(b2, b3)
    return np.degrees(np.arctan2(np.sqrt((b2**2).sum(-1)) * (b1 * n2).sum(-1), (n1 * n2).sum(-1)))


def states(phi, cores):
    """Core-state sequence (frames, molecules): index of the last core visited; cores = [(lo, hi) of |phi|], signed if lo is a tuple."""
    s = np.full(phi.shape, -1, np.int8)
    for k, test in enumerate(cores):
        s[test(phi)] = k
    for f in range(1, len(s)):
        s[f] = np.where(s[f] < 0, s[f - 1], s[f])
    return s


def main() -> int:
    out, path = sys.argv[1:3]
    res: dict = {}
    with h5py.File(path) as h:
        g = h["particles/all"]
        m = g["mass"][:]
        el = np.array(["H" if q < 2 else "Li" if q < 8 else "C" if q < 13 else "O" if q < 17 else "F" if q < 20 else "P" for q in m])
        mol = molecules(g, el)
        want = {(sp, k): mol[sp][:, None] + np.array(a) for sp, d in ESTER.items() for k, a in d.items()}
        want[("EMC", "ethyl C-C-O-C")] = mol["EMC"][:, None] + np.array(ETHYL)
        dt = float(g["position/time"][1] - g["position/time"][0])
        phi: dict = {k: [] for k in want}
        for a in range(500, g["position/value"].shape[0], 500):
            x = g["position/value"][a : a + 500]
            for k, idx in want.items():
                phi[k].append(dihedral(np.moveaxis(x[:, idx].astype(float), 2, 0)))
    for (sp, k), p in phi.items():
        p = np.concatenate(p)  # (frames, molecules)
        nf, nm = p.shape
        r = {"molecules": nm, "ns": nf * dt / 1000}
        if k == "ethyl C-C-O-C":
            s = states(p, [lambda q: np.abs(q) > 140, lambda q: (q > 40) & (q < 100), lambda q: (q < -40) & (q > -100)])
            ok = s[0] >= 0
            r["anti"] = float((s[:, ok] == 0).mean())
            block = np.array([(b[:, ok] == 0).mean() for b in np.array_split(s, 5)])
            r["se_anti"] = float(block.std(ddof=1) / 5**0.5)
            jumps = int((s[1:, ok] != s[:-1, ok]).sum())
        else:
            s = states(p, [lambda q: np.abs(q) < 60, lambda q: np.abs(q) > 120])
            ok = s[0] >= 0
            r["trans"] = float((s[:, ok] == 1).mean())
            r["molecules_ever_trans"] = int((s[:, ok] == 1).any(0).sum())
            r["trans_at_start"] = int((s[0, ok] == 1).sum())
            jumps = int((s[1:, ok] != s[:-1, ok]).sum())
        r["jumps"] = jumps
        r["jumps_per_molecule_and_ns"] = jumps / (ok.sum() * nf * dt / 1000)
        h_, _ = np.histogram(np.abs(p), bins=36, range=(0, 180), density=True)
        r["hist_abs_phi_5deg"] = h_.round(6).tolist()
        res[f"{sp} {k}"] = r
    Path(out).write_text(json.dumps(res))
    print(
        path.split("/")[-3],
        {k: {q: (round(w, 5) if isinstance(w, float) else w) for q, w in v.items() if not q.startswith("hist")} for k, v in res.items()},
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
