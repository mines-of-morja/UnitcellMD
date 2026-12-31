"""Molecular stress of stored frames, split by species pair and term (stress.c), one npz per run.

    HDF5_USE_FILE_LOCKING=FALSE ucmd-analysis/.venv/bin/python stress_split.py LIBSTRESS.so A1 OUTDIR gk/T25_s1a [...] [--frames 0,3000]
Parameters come from the package's system.json (part 1 showed that they are the printed ones). Saved in bar (virial/V):
w[frame, pair, term, comp] with the terms r^-12, r^-6, Coulomb direct, Coulomb reciprocal and comp xx yy zz xy xz yz; kin[frame, species, comp].
"""

import ctypes
import json
import sys
import tomllib
from pathlib import Path

import numpy as np

BAR = 1e25 / 6.02214076e23
RC, ALPHA, KMAX = (
    1.4,
    2.1,
    9,
)  # own Ewald split; neglected terms about 3e-5 of the direct one


class Box:
    def __init__(self, pkg):
        doc = json.loads((pkg / "system.json").read_text())
        at = doc["forcefield"]["atom_types"]
        names = list(at)
        self.species = [c["molecule_type"] for c in doc["components"]]
        assert len(set(self.species)) == len(self.species)
        q, t, mass, mol, first, n = [], [], [], [], [0], 0
        for c in doc["components"]:
            a = doc["molecule_types"][c["molecule_type"]]["atoms"]
            q += [x["charge_e"] for x in a] * c["count"]
            t += [names.index(x["type"]) for x in a] * c["count"]
            mass += [x["mass_amu"] for x in a] * c["count"]
            mol += [n + i for i in range(c["count"]) for _ in a]
            n += c["count"]
            first.append(len(q))
        self.q, self.mass = np.array(q, float), np.array(mass, float)
        self.t, self.mol, self.first = (np.array(v, np.int32) for v in (t, mol, first))
        s, e = (
            np.array([at[k][w] for k in names]) for w in ("sigma_nm", "epsilon_kjmol")
        )
        s6 = np.sqrt(np.outer(s, s)) ** 6
        e = np.sqrt(np.outer(e, e))
        self.c12, self.c6 = 4 * e * s6**2, 4 * e * s6
        self.head = np.searchsorted(self.mol, np.arange(n))
        self.M = np.bincount(self.mol, self.mass)
        self.ms = np.repeat(
            np.arange(len(first) - 1), [c["count"] for c in doc["components"]]
        )

    def com(self, x):
        return (
            np.stack([np.bincount(self.mol, self.mass * x[:, c]) for c in range(3)], 1)
            / self.M[:, None]
        )


SYM = ((0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2))


def frame(lib, b, x, v, L):
    y = x - x[b.head][b.mol]
    y -= L * np.round(y / L)
    u = y - b.com(y)[b.mol]
    ns = len(b.species)
    m, a = (np.zeros((ns * (ns + 1) // 2, 4, 6)) for _ in range(2))
    ptr = lambda z: z.ctypes.data_as(ctypes.c_void_p)
    x, u = np.ascontiguousarray(x), np.ascontiguousarray(u)
    f = ctypes.c_double
    lib.split(
        len(x),
        ns,
        ptr(b.first),
        ptr(b.mol),
        ptr(x),
        ptr(u),
        ptr(b.q),
        ptr(b.t),
        len(b.c6),
        ptr(b.c12),
        ptr(b.c6),
        f(L),
        f(RC),
        f(ALPHA),
        KMAX,
        ptr(m),
        ptr(a),
    )
    P = b.com(v)
    k = np.stack([np.bincount(b.ms, b.M * P[:, i] * P[:, j], ns) for i, j in SYM], 1)
    f = BAR / L**3
    return m * f, a * f, k * f


if __name__ == "__main__":
    import h5py  # only here: check_split.py runs in an environment without it

    lib = ctypes.CDLL(sys.argv[1])
    a1, out = Path(sys.argv[2]), Path(sys.argv[3])
    runs = [r for r in sys.argv[4:] if "/" in r or r.startswith("emc_")]
    for run in runs:
        d = a1 / "runs" / run
        with h5py.File(d / "out/trajectory.h5", "r") as h:
            p = h["particles/all"]
            step = p["position/step"][:]
            idx = range(len(step))
            if "--frames" in sys.argv:
                want = [
                    int(s) for s in sys.argv[sys.argv.index("--frames") + 1].split(",")
                ]
                idx = np.searchsorted(step, want)
            b = Box(d / tomllib.loads((d / "run.toml").read_text())["system"])
            w, at, kin, Ls = [], [], [], []
            for i in idx:
                L = float(p["box/edges/value"][i][0, 0])
                r = frame(
                    lib,
                    b,
                    p["position/value"][i].astype(float),
                    p["velocity/value"][i].astype(float),
                    L,
                )
                for lst, z in zip((w, at, kin), r, strict=True):
                    lst.append(z)
                Ls.append(L)
        np.savez(
            out / (run.replace("/", "_") + ".npz"),
            w=w,
            at=at,
            kin=kin,
            L=Ls,
            step=step[list(idx)],
            species=b.species,
        )
        print(run, len(w), flush=True)
