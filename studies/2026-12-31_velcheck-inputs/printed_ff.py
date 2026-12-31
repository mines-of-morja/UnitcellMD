"""M1's force field from its printed sources and an own evaluation of it. No code and no file of ucmd-builder is used.

Sources (files given on the command line of the callers, not committed: third-party text):
- DMC, EMC, VC: LIG.lammps.lmp written by the LigParGen 3.0.1 server (kcal/mol, Angstrom, K(x-x0)^2, OPLS Fourier V1..V4). ucmd-builder's
  library was transcribed from the *GROMACS* file (kJ/mol, nm, k/2, Ryckaert-Bellemans), so units, factor 1/2 and torsion form are independent.
- EC: Caleman 2012 topology 96-49-1.top with its oplsaaff.itp, resolved by the parser below.
- PF6-: CL&P il.ff (kJ/mol, Angstrom, k/2). Li+: Jensen & Jorgensen 2006 (sigma 2.87 A, epsilon 0.0005 kcal/mol).
OPLS conventions (Jorgensen 1996): geometric sigma and epsilon, 1-2 and 1-3 excluded, 1-4 times 0.5 (LJ and Coulomb).
"""

import math
import re
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

KCAL = 4.184
# CODATA 2018, written out here on purpose (not imported from any component)
K_E = (
    1.602176634e-19**2 * 6.02214076e23 / (4 * math.pi * 8.8541878128e-12) * 1e6
)  # kJ/mol nm / e^2


@dataclass
class Mol:
    name: str
    q: np.ndarray
    sig: np.ndarray  # nm
    eps: np.ndarray  # kJ/mol
    mass: np.ndarray
    bonds: list = field(default_factory=list)  # i j r0 k   (E = k/2 (r-r0)^2)
    angles: list = field(default_factory=list)  # i j k th0 k
    fourier: list = field(default_factory=list)  # i j k l V1..V4 kJ/mol
    rb: list = field(default_factory=list)  # i j k l c0..c5
    impropers: list = field(
        default_factory=list
    )  # i j k l K n : K(1 - cos(n phi)), n = 2


def ligpargen_lammps(path, name):
    sec, cur = {}, None
    for line in Path(path).read_text().splitlines():
        s = line.strip()
        if not s:
            continue
        if re.match(r"^[A-Z][A-Za-z ]+$", s):
            cur = s
            sec[cur] = []
        elif cur:
            sec[cur].append([float(x) for x in s.split()])
    n = len(sec["Atoms"])
    row = {k: {int(r[0]): r[1:] for r in v} for k, v in sec.items()}
    typ = [int(r[2]) for r in sec["Atoms"]]
    pc = row["Pair Coeffs"]
    m = Mol(
        name,
        np.array([r[3] for r in sec["Atoms"]]),
        np.array([pc[t][1] / 10 for t in typ]),
        np.array([pc[t][0] * KCAL for t in typ]),
        np.array([row["Masses"][t][0] for t in typ]),
    )
    assert n == len(m.q)
    for _, t, i, j in sec["Bonds"]:
        k, r0 = row["Bond Coeffs"][int(t)]
        m.bonds.append((int(i) - 1, int(j) - 1, r0 / 10, 2 * k * KCAL * 100))
    for _, t, i, j, k in sec["Angles"]:
        kk, th = row["Angle Coeffs"][int(t)]
        m.angles.append(
            (int(i) - 1, int(j) - 1, int(k) - 1, math.radians(th), 2 * kk * KCAL)
        )
    for _, t, *a in sec["Dihedrals"]:
        m.fourier.append(
            (
                *[int(x) - 1 for x in a],
                *[v * KCAL for v in row["Dihedral Coeffs"][int(t)]],
            )
        )
    for _, t, *a in sec.get("Impropers", []):
        kk, d, nn = row["Improper Coeffs"][int(t)]
        assert d == -1 and nn == 2
        m.impropers.append((*[int(x) - 1 for x in a], kk * KCAL, 2))
    return m


def _sections(path):
    out, cur = [], None
    for line in Path(path).read_text().splitlines():
        s = line.split(";")[0].strip()
        if not s or s[0] == "#":
            continue
        h = re.match(r"\[\s*(\w+)\s*\]", s)
        if h:
            cur = h.group(1)
        elif cur:
            out.append((cur, s.split()))
    return out


def caleman_ec(top, itp):
    """EC from the original topology; bonded types looked up by bond type name in oplsaaff.itp (own lookup)."""
    lib = _sections(itp)
    at = {r[0]: (r[1], float(r[-2]), float(r[-1])) for s, r in lib if s == "atomtypes"}
    t = _sections(top)
    atoms = [r for s, r in t if s == "atoms"]
    bt = [at[r[1]][0] for r in atoms]

    def look(sec, names):
        best = None
        for s, r in lib:
            if s != sec:
                continue
            key = r[: len(names)]
            for cand in (names, names[::-1]):
                if all(k == c or k == "X" for k, c in zip(key, cand)):
                    wild = key.count("X")
                    if best is None or wild < best[0]:
                        best = (wild, r[len(names) + 1 :])
        assert best, (sec, names)
        return [float(x) for x in best[1]]

    m = Mol(
        "EC",
        np.array([float(r[6]) for r in atoms]),
        np.array([at[r[1]][1] for r in atoms]),
        np.array([at[r[1]][2] for r in atoms]),
        np.array([float(r[7]) for r in atoms]),
    )
    for s, r in t:
        idx = [int(x) - 1 for x in r if re.match(r"^\d+$", x)]
        if s == "bonds":
            i, j = idx[:2]
            m.bonds.append((i, j, *look("bondtypes", [bt[i], bt[j]])[:2]))
        elif s == "angles":
            a = idx[:3]
            th, k = look("angletypes", [bt[x] for x in a])[:2]
            m.angles.append((*a, math.radians(th), k))
        elif s == "dihedrals":
            a = idx[:4]
            m.rb.append((*a, *look("dihedraltypes", [bt[x] for x in a])[:6]))
    m.pairs_printed = sorted(
        tuple(sorted((int(r[0]) - 1, int(r[1]) - 1))) for s, r in t if s == "pairs"
    )
    return m


def clp_pf6(path):
    rows = [
        line.split()
        for line in Path(path).read_text().splitlines()
        if line.strip() and line[0] != "#"
    ]
    p = next(r for r in rows if r[:2] == ["P", "P"] and len(r) == 7)
    f = next(r for r in rows if r[:2] == ["FP", "F"] and len(r) == 7)
    b = next(r for r in rows if r[:3] == ["P", "F", "harm"])
    a = next(r for r in rows if r[:4] == ["F", "P", "F", "harm"])
    a7 = [p] + [f] * 6
    m = Mol(
        "PF6",
        np.array([float(r[3]) for r in a7]),
        np.array([float(r[5]) / 10 for r in a7]),
        np.array([float(r[6]) for r in a7]),
        np.array([float(r[2]) for r in a7]),
    )
    m.bonds = [(0, i, float(b[3]) / 10, float(b[4]) * 100) for i in range(1, 7)]
    trans = {(1, 2), (3, 4), (5, 6)}  # fftool drops angles far from 90 degrees
    m.angles = [
        (i, 0, j, math.radians(float(a[4])), float(a[5]))
        for i in range(1, 7)
        for j in range(i + 1, 7)
        if (i, j) not in trans
    ]
    return m


def jj_li():
    return Mol(
        "Li",
        np.array([1.0]),
        np.array([0.287]),
        np.array([0.0005 * KCAL]),
        np.array([6.941]),
    )


def path_pairs(m):
    """(1-2 and 1-3 pairs, 1-4 pairs) from powers of the bond graph's adjacency matrix."""
    n = len(m.q)
    a = np.eye(n, dtype=int)
    for i, j, *_ in m.bonds:
        a[i, j] = a[j, i] = 1
    r2, r3 = (a @ a) > 0, (a @ a @ a) > 0
    ex = [(i, j) for i in range(n) for j in range(i + 1, n) if r2[i, j]]
    p14 = [
        (i, j) for i in range(n) for j in range(i + 1, n) if r3[i, j] and not r2[i, j]
    ]
    return ex, p14


def dihedral(x):
    """phi in (-pi, pi], trans = pi (IUPAC)."""
    b1, b2, b3 = x[1] - x[0], x[2] - x[1], x[3] - x[2]
    n1, n2 = np.cross(b1, b2), np.cross(b2, b3)
    return math.atan2(np.dot(np.cross(n1, n2), b2 / np.linalg.norm(b2)), np.dot(n1, n2))


def lj(s1, e1, s2, e2, r):
    s6 = (s1 * s2 / r**2) ** 3  # geometric sigma: sigma_ij^2 = s1 s2
    return 4 * np.sqrt(e1 * e2) * (s6 * s6 - s6)


def bonded(m, x):
    e = {"bond": 0.0, "angle": 0.0, "dihedral": 0.0, "improper": 0.0}
    for i, j, r0, k in m.bonds:
        e["bond"] += 0.5 * k * (np.linalg.norm(x[i] - x[j]) - r0) ** 2
    for i, j, k, th, kk in m.angles:
        u, v = x[i] - x[j], x[k] - x[j]
        c = np.dot(u, v) / np.linalg.norm(u) / np.linalg.norm(v)
        e["angle"] += 0.5 * kk * (math.acos(max(-1, min(1, c))) - th) ** 2
    for i, j, k, l_, v1, v2, v3, v4 in m.fourier:
        p = dihedral(x[[i, j, k, l_]])
        e["dihedral"] += 0.5 * (
            v1 * (1 + math.cos(p))
            + v2 * (1 - math.cos(2 * p))
            + v3 * (1 + math.cos(3 * p))
            + v4 * (1 - math.cos(4 * p))
        )
    for i, j, k, l_, *c in m.rb:
        cp = math.cos(dihedral(x[[i, j, k, l_]]) - math.pi)
        e["dihedral"] += sum(cn * cp**n for n, cn in enumerate(c))
    for i, j, k, l_, kk, n in m.impropers:
        e["improper"] += kk * (1 - math.cos(n * dihedral(x[[i, j, k, l_]])))
    return e


def single(m, x, qscale=1.0):
    e = bonded(m, x)
    ex, p14 = path_pairs(m)
    skip, half = set(ex), set(p14)
    q = m.q * qscale
    e.update(coulomb=0.0, lj=0.0, lj14=0.0)
    for i in range(len(q)):
        for j in range(i + 1, len(q)):
            if (i, j) in skip:
                continue
            r = np.linalg.norm(x[i] - x[j])
            f = 0.5 if (i, j) in half else 1.0
            e["coulomb"] += f * K_E * q[i] * q[j] / r
            e["lj14" if (i, j) in half else "lj"] += f * lj(
                m.sig[i], m.eps[i], m.sig[j], m.eps[j], r
            )
    return e


def pair(m1, x1, s1, m2, x2, s2):
    r = np.linalg.norm(x1[:, None] - x2[None], axis=2)
    c = K_E * (s1 * m1.q[:, None] * s2 * m2.q[None] / r).sum()
    v = lj(m1.sig[:, None], m1.eps[:, None], m2.sig[None], m2.eps[None], r).sum()
    return float(c), float(v)


def load(src):
    """src: folder with lpg/{DMC,EMC,VC}/LIG.lammps.lmp, ec/96-49-1.top, ec/oplsaaff.itp, clp/il.ff"""
    out = {
        n: ligpargen_lammps(f"{src}/lpg/{n}/LIG.lammps.lmp", n)
        for n in ("DMC", "EMC", "VC")
    }
    out["EC"] = caleman_ec(f"{src}/ec/96-49-1.top", f"{src}/ec/oplsaaff.itp")
    out["PF6"] = clp_pf6(f"{src}/clp/il.ff")
    out["Li"] = jj_li()
    return out
