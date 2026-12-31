"""Atomic pressure tensor, kinetic energy and molecular pressure of stored frames, from the printed numbers, against the thermo log.

    tools/oracle/.venv/bin/python check_tensor.py SOURCES A1 FRAMES.npz > tensor.json
FRAMES.npz comes from extract_frames.py (ucmd-analysis venv has h5py, the oracle venv has scipy).
Own analytic pair virials, own Ewald stress; bonded terms by own finite strain of printed_ff.bonded.
"""

import json
import math
import sys
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree
from scipy.special import erfc

import printed_ff as P

BAR = 1e25 / 6.02214076e23
RC, ALPHA, KMAX = 1.4, 3.3, 21
SCALE = {"Li": 0.75, "PF6": 0.75}
src, a1, npz = sys.argv[1], Path(sys.argv[2]), np.load(sys.argv[3])
ff = P.load(src)
VO = ((0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2))


def build(doc):
    q, sig, eps, mass, skip, p14, mols, o0 = [], [], [], [], [], [], [], 0
    for c in doc["components"]:
        m = ff[c["molecule_type"]]
        names = [a["name"] for a in doc["molecule_types"][c["molecule_type"]]["atoms"]]
        n = len(names)
        o = np.arange(n)
        if m.name == "EC":
            o = np.array(
                [
                    next(
                        i
                        for i, a in enumerate(names)
                        if int("".join(h for h in a if h.isdigit())) == k + 1
                    )
                    for k in range(n)
                ]
            )
        ex, q14 = P.path_pairs(m)
        for _ in range(c["count"]):
            a = np.empty((4, n))
            a[:, o] = m.q * SCALE.get(m.name, 1.0), m.sig, m.eps, m.mass
            for lst, v in zip((q, sig, eps, mass), a):
                lst.append(v)
            skip += [tuple(sorted((o0 + o[i], o0 + o[j]))) for i, j in ex]
            p14 += [tuple(sorted((o0 + o[i], o0 + o[j]))) for i, j in q14]
            mols.append((o0, o, m))
            o0 += n
    return (
        *map(np.concatenate, (q, sig, eps, mass)),
        np.array(skip),
        np.array(p14),
        mols,
    )


def nonbonded(X, L, top, tensor=True):
    """Energies (lj within RC, coulomb by Ewald, tail) and the 3x3 virial of all of them, 1-4 pairs included."""
    q, sig, eps, _, sk, f4, _ = top
    N, V = len(q), L**3
    W = np.zeros((3, 3))
    mic = lambda d: d - L * np.round(d / L)
    pr = cKDTree(np.mod(X, L), boxsize=L).query_pairs(RC, output_type="ndarray")
    pr.sort(axis=1)
    bad = np.concatenate([sk, f4])
    pr = pr[~np.isin(pr[:, 0] * N + pr[:, 1], bad[:, 0] * N + bad[:, 1])]
    e = {"lj": 0.0, "coulomb": 0.0, "lj14": 0.0}
    for pairs, flj, kind in ((pr, 1.0, "full"), (f4, 0.5, "14"), (sk, 0.0, "excl")):
        i, j = pairs.T
        d = mic(X[i] - X[j])
        r2 = (d**2).sum(1)
        r = np.sqrt(r2)
        qq = P.K_E * q[i] * q[j]
        gauss = 2 * ALPHA / math.sqrt(math.pi) * np.exp(-((ALPHA * r) ** 2))
        c = {"full": 0.0, "14": 0.5, "excl": 1.0}[kind]
        # full: erfc/r ; 1-4: (0.5 - erf)/r ; excluded: -erf/r
        pref = erfc(ALPHA * r) - c
        e["coulomb"] += float((qq * pref / r).sum())
        rf = qq * (pref / r + gauss)  # -r dU/dr
        if flj:
            s6 = (sig[i] * sig[j] / r2) ** 3
            e4 = flj * 4 * np.sqrt(eps[i] * eps[j])
            e["lj" if kind == "full" else "lj14"] = float((e4 * (s6 * s6 - s6)).sum())
            rf = rf + e4 * (12 * s6 * s6 - 6 * s6)
        W += (d * (rf / r2)[:, None]).T @ d
    e["coulomb"] -= P.K_E * ALPHA / math.sqrt(math.pi) * float((q**2).sum())
    nn = np.arange(-KMAX, KMAX + 1)
    ph = [np.exp(2j * np.pi / L * np.outer(nn, X[:, a])) for a in range(3)]
    for h in range(KMAX + 1):
        qx = q * ph[0][KMAX + h]
        for ky in range(-KMAX, KMAX + 1):
            n2 = h * h + ky * ky + nn**2
            sel = (n2 > 0) & (n2 <= KMAX**2)
            if not sel.any():
                continue
            S2 = np.abs(ph[2][sel] @ (qx * ph[1][KMAX + ky])) ** 2
            k = (
                2
                * np.pi
                / L
                * np.c_[np.full(sel.sum(), h), np.full(sel.sum(), ky), nn[sel]]
            )
            k2 = (k**2).sum(1)
            t = (
                (1 if h == 0 else 2)
                * P.K_E
                * 2
                * np.pi
                / V
                * np.exp(-k2 / 4 / ALPHA**2)
                / k2
                * S2
            )
            e["coulomb"] += float(t.sum())
            W += (
                np.eye(3) * t.sum()
                - (k * (t * 2 * (1 / k2 + 1 / (4 * ALPHA**2)))[:, None]).T @ k
            )
    u, cnt = np.unique(np.c_[sig, eps], axis=0, return_counts=True)
    s6 = (u[:, None, 0] * u[None, :, 0]) ** 3
    e4 = 4 * np.sqrt(u[:, None, 1] * u[None, :, 1]) * cnt[:, None] * cnt[None]
    e["tail"] = float(
        2 * np.pi / V * (e4 * (s6**2 / (9 * RC**9) - s6 / (3 * RC**3))).sum()
    )
    W += (
        np.eye(3)
        / 3
        * float(
            2
            * np.pi
            / V
            * (e4 * (12 * s6**2 / (9 * RC**9) - 6 * s6 / (3 * RC**3))).sum()
        )
    )
    return e, W


def bonded_all(X, L, mols, strain=None):
    e = 0.0
    for o0, o, m in mols:
        if not m.bonds:
            continue
        x = X[o0 : o0 + len(o)]
        x = x - L * np.round((x - x[0]) / L)
        if strain is not None:
            x = x @ strain
        e += sum(P.bonded(m, x[o]).values())
    return e


res = {}
for key in sorted({k.rsplit("|", 1)[0] for k in npz.files}):
    run, step = key.split("|")
    x, v, L = (
        npz[key + "|x"].astype(float),
        npz[key + "|v"].astype(float),
        float(npz[key + "|L"]),
    )
    log = json.loads(str(npz[key + "|log"]))
    top = build(json.loads((a1 / f"packages/{run}.ucsys/system.json").read_text()))
    mass, mols, V = top[3], top[6], L**3
    e, W = nonbonded(x, L, top)
    epot = sum(e.values()) + bonded_all(x, L, mols)
    K = (v * mass[:, None]).T @ v
    out = {
        "E": [epot, log["potential_kjmol"]],
        "K": [0.5 * float(np.trace(K)), log["kinetic_kjmol"]],
    }
    if "pressure_xy_bar" in log:
        h = 1e-4
        for a, b in VO:
            es = []
            for s in (1, -1):
                d = np.eye(3)
                d[a, b] += s * h
                es.append(bonded_all(x, L, mols, d))
            w = -(es[0] - es[1]) / 2 / h
            W[a, b] += w
            if a != b:
                W[b, a] += w
        p = (K + W) / V * BAR
        ax = "xyz"
        out["P_bar"] = {
            ax[a] + ax[b]: [float(p[a, b]), log[f"pressure_{ax[a]}{ax[b]}_bar"]]
            for a, b in VO
        }
    else:  # molecular pressure: own energy differences with rigid molecules, OpenMM's recipe
        kcom, es, dv = 0.0, [], 1e-3
        cen = []
        for o0, o, m in mols:
            s = slice(o0, o0 + len(o))
            kcom += float(((mass[s, None] * v[s]).sum(0) ** 2).sum() / mass[s].sum())
            y = x[s] - L * np.round((x[s] - x[o0]) / L)
            cen.append((s, y, y.mean(0)))
        for f in (1 + dv, 1 - dv):
            g = f ** (1 / 3)
            z = np.empty_like(x)
            for s, y, c in cen:
                z[s] = y + (g - 1) * c
            es.append(sum(nonbonded(z, L * g, top)[0].values()))
        out["P_mol_bar"] = [
            (kcom / 3 / V - (es[0] - es[1]) / (2 * dv * V)) * BAR,
            log["pressure_bar"],
        ]
        out["P_mol_kin_bar"] = kcom / 3 / V * BAR
    res[key] = out
print(json.dumps(res, indent=1))
