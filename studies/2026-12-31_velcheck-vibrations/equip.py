"""E4 in the 30 ns production runs: kinetic temperature of single internal coordinates (stretches, bends, torsions).

    equip.py b_modes.json T_STAR OUT.json trajectory.h5 [trajectory.h5 ...]        (every 100th frame from 1 ns on)

For any coordinate q(x) and any geometry u = M^(-1/2) dq/dx / |M^(-1/2) dq/dx| is a unit vector, so <(u . M^(1/2) v)^2> = kT exactly.
This needs no reference geometry and no assignment. Expected on step at 1 fs: T* sum_k (u . L_k)^2 f(nu_k), with the modes L_k of way B and
f = s sqrt(1 - s^2)/asin(s). Errors: 10 time blocks per run.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import h5py
import numpy as np

from compare import t_on

KB = 0.00831446261815324
NAMES = {(1, "Li"): "Li", (7, "P"): "PF6", (10, "O"): "EC", (12, "C"): "DMC", (15, "C"): "EMC", (8, "C"): "VC"}
COORD = {  # name: atom lists (indices in the molecule)
    "EC": {"C-H stretch": [(3, 6), (3, 7), (4, 8), (4, 9)], "C=O stretch": [(0, 1)], "C-O stretch": [(1, 2), (1, 5), (2, 3), (4, 5)],
           "H-C-H bend": [(6, 3, 7), (8, 4, 9)], "ring torsion O-C-C-O": [(2, 3, 4, 5)]},
    "DMC": {"C-H stretch": [(5, 6), (5, 7), (5, 8), (4, 9), (4, 10), (4, 11)], "C=O stretch": [(2, 0)], "C-O stretch": [(1, 0), (3, 0), (4, 3), (5, 1)],
            "H-C-H bend": [(6, 5, 7), (9, 4, 10)], "C-O-C bend": [(5, 1, 0), (4, 3, 0)], "torsion C-O-C-O": [(5, 1, 0, 3), (4, 3, 0, 1)],
            "torsion methyl": [(6, 5, 1, 0), (9, 4, 3, 0)]},
    "EMC": {"C-H stretch": [(6, 7), (6, 8), (6, 9), (5, 10), (5, 11), (4, 12), (4, 13), (4, 14)], "C=O stretch": [(2, 0)],
            "C-O stretch": [(1, 0), (3, 0), (4, 3), (5, 1)], "H-C-H bend": [(7, 6, 8), (10, 5, 11), (12, 4, 13)], "C-O-C bend": [(5, 1, 0), (4, 3, 0)],
            "torsion C-O-C-O": [(5, 1, 0, 3), (4, 3, 0, 1)], "torsion ethyl C-C-O-C": [(6, 5, 1, 0)], "torsion methyl": [(12, 4, 3, 0)]},
    "PF6": {"P-F stretch": [(0, k) for k in range(1, 7)], "F-P-F bend": [(1, 0, 3), (1, 0, 5), (3, 0, 5), (2, 0, 4)]},
}  # fmt: skip


def dot(a, b):
    return (a * b).sum(-1)


def value(x):
    """Stretch, bend (cos) or torsion (tan-free form) from x (atoms, ..., 3); analytic, for complex steps."""
    if len(x) == 2:
        return np.sqrt(dot(x[0] - x[1], x[0] - x[1]))
    if len(x) == 3:
        a, b = x[0] - x[1], x[2] - x[1]
        return dot(a, b) / np.sqrt(dot(a, a) * dot(b, b))
    b1, b2, b3 = x[1] - x[0], x[2] - x[1], x[3] - x[2]
    n1, n2 = np.cross(b1, b2), np.cross(b2, b3)
    s, c = np.sqrt(dot(b2, b2)) * dot(b1, n2), dot(n1, n2)
    # d(phi) = (c ds - s dc)/(s^2 + c^2): freeze the real parts so that the imaginary part of the result is d(phi)
    return (c.real * s - s.real * c) / (s.real**2 + c.real**2)


def unit(x, m):
    """Mass-weighted unit gradient (atoms, ..., 3) of the coordinate at x (atoms, ..., 3)."""
    g = np.empty(x.shape)
    for a in range(x.shape[0]):
        for i in range(3):
            z = x.astype(complex)
            z[a, ..., i] += 1e-30j
            g[a, ..., i] = value(z).imag / 1e-30
    g /= np.sqrt(m).reshape(-1, *[1] * (x.ndim - 1))
    return g / np.sqrt((g**2).sum((0, -1), keepdims=True))


def molecules(g, elements):
    mi = g["molecule_index"][:]
    first = np.flatnonzero(np.r_[True, mi[1:] != mi[:-1]])
    size = np.diff(np.r_[first, len(mi)])
    out = {}
    for f, n in zip(first, size):
        out.setdefault(NAMES[(int(n), elements[f])], []).append(f)
    return {k: np.array(v) for k, v in out.items()}


def main() -> int:
    b = json.loads(Path(sys.argv[1]).read_text())["species"]
    t_star, out = float(sys.argv[2]), sys.argv[3]
    acc: dict[str, list] = {}
    blocks = 0
    for path in sys.argv[4:]:
        with h5py.File(path) as h:
            g = h["particles/all"]
            m = g["mass"][:]
            el = np.array(["H" if q < 2 else "Li" if q < 8 else "C" if q < 13 else "O" if q < 17 else "F" if q < 20 else "P" for q in m])
            mol = molecules(g, el)
            frames = np.arange(500, 15001, 100)
            fx = {f: (g["position/value"][f].astype(float), g["velocity/value"][f].astype(float)) for f in frames}
        for part in np.array_split(frames, 10):
            tmp: dict[str, list] = {}
            for f in part:
                x, v = fx[f]
                for sp, start in mol.items():
                    n = {"Li": 1, "PF6": 7, "EC": 10, "DMC": 12, "EMC": 15, "VC": 8}[sp]
                    idx = start[:, None] + np.arange(n)
                    mm = m[idx[0]]
                    vc = (mm[:, None] * v[idx]).sum(1) / mm.sum()
                    tmp.setdefault(sp + "|centre", []).append(mm.sum() * (vc**2).mean() / KB)
                    for name, lists in COORD.get(sp, {}).items():
                        for atoms in lists:
                            a = np.array(atoms)
                            u = unit(np.moveaxis(x[idx[:, a]], 1, 0), mm[a])
                            p = (u * np.moveaxis(v[idx[:, a]], 1, 0) * np.sqrt(mm[a])[:, None, None]).sum((0, -1))
                            tmp.setdefault(f"{sp}|{name}", []).append((p**2).mean() / KB)
            for k, q in tmp.items():
                acc.setdefault(k, []).append(np.mean(q))
            blocks += 1
    res = {}
    for k, q in acc.items():
        sp, name = k.split("|")
        want = 1.0
        if name != "centre":
            c = max(b[sp]["conformers"], key=lambda r: r["count"])
            xr, mm, vec, nu = np.array(c["x_nm"]), np.array(b[sp]["masses"]), np.array(c["vectors"]), np.array(c["nu_cm1"])
            w = []
            for atoms in COORD[sp][name]:
                a = np.array(atoms)
                full = np.zeros((len(mm), 3))
                full[a] = unit(xr[a][:, None], mm[a])[:, 0]
                w.append(((vec @ full.ravel()) ** 2 * np.where(nu > 1, t_on(np.abs(nu)), 1.0)).sum())
            want = float(np.mean(w))
        t, se = float(np.mean(q)), float(np.std(q, ddof=1) / np.sqrt(len(q)))
        res[k] = {"T_K": t, "se": se, "expected_K": want * t_star, "ratio": t / (want * t_star), "se_ratio": se / (want * t_star)}
        print(f"{k:30s} {t:7.2f} +- {se:4.2f}  expected {want * t_star:7.2f}  ratio {t / want / t_star:.4f} +- {se / want / t_star:.4f}")
    Path(out).write_text(json.dumps(res, indent=1))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
