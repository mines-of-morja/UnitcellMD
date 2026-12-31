"""The whole A1 box from the printed numbers (printed_ff.py), own numpy evaluation, against what the engine logged at step 0.

    tools/oracle/.venv/bin/python check_box.py SOURCES A1 nvt/T25_s1 gk/T25_s1a [...] > box.json
Own Ewald sum (no mesh), own LJ list, analytic tail, atomic virial. Pressure = (2K + W)/(3V), with K as logged.
"""

import json
import math
import sys
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree
from scipy.special import erfc

import printed_ff as P

BAR = 1e25 / 6.02214076e23  # 1 kJ/mol/nm^3 in bar
RC, ALPHA, KMAX = 1.4, 3.3, 21
SCALE = {"Li": 0.75, "PF6": 0.75}
src, a1, runs = sys.argv[1], Path(sys.argv[2]), sys.argv[3:]
ff = P.load(src)


def evaluate(pkg):
    doc = json.loads((pkg / "system.json").read_text())
    X = np.load(pkg / "positions.npy")
    L = np.diag(np.array(doc["cell_nm"]))[0]
    V = L**3
    q, sig, eps, _mid = [], [], [], []
    bi, bj, br, bk, skip, p14, o0 = [], [], [], [], [], [], 0
    E = {"bond": 0.0, "angle": 0.0, "dihedral": 0.0, "improper": 0.0}
    for c in doc["components"]:
        n_ = c["molecule_type"]
        m = ff[n_]
        names = [a["name"] for a in doc["molecule_types"][n_]["atoms"]]
        n = len(names)
        o = np.arange(n)
        if n_ == "EC":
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
            x = X[o0 : o0 + n]
            x = x - L * np.round((x - x[0]) / L)
            for k, v in P.bonded(m, x[o]).items():
                E[k] += v
            qq = np.empty(n)
            ss = np.empty(n)
            ee = np.empty(n)
            qq[o], ss[o], ee[o] = m.q * SCALE.get(n_, 1.0), m.sig, m.eps
            q.append(qq)
            sig.append(ss)
            eps.append(ee)
            for i, j, r0, k in m.bonds:
                bi.append(o0 + o[i])
                bj.append(o0 + o[j])
                br.append(r0)
                bk.append(k)
            skip += [(o0 + o[i], o0 + o[j]) for i, j in ex]
            p14 += [(o0 + o[i], o0 + o[j]) for i, j in q14]
            o0 += n
    q, sig, eps = map(np.concatenate, (q, sig, eps))
    N = len(q)
    mic = lambda d: d - L * np.round(d / L)
    r = np.linalg.norm(mic(X[bi] - X[bj]), axis=1)
    w_bond = float((-np.array(bk) * (r - np.array(br)) * r).sum())
    # pairs within the cutoff
    pr = cKDTree(np.mod(X, L), boxsize=L).query_pairs(RC, output_type="ndarray")
    pr.sort(axis=1)
    code = pr[:, 0] * N + pr[:, 1]
    sk = np.array([sorted(p) for p in skip])
    f4 = np.array([sorted(p) for p in p14])
    pr = pr[
        ~np.isin(
            code, np.concatenate([sk[:, 0] * N + sk[:, 1], f4[:, 0] * N + f4[:, 1]])
        )
    ]
    d = np.linalg.norm(mic(X[pr[:, 0]] - X[pr[:, 1]]), axis=1)
    i, j = pr.T
    s6 = (sig[i] * sig[j] / d**2) ** 3
    e4 = 4 * np.sqrt(eps[i] * eps[j])
    E["lj"] = float((e4 * (s6 * s6 - s6)).sum())
    w_lj = float((e4 * (12 * s6 * s6 - 6 * s6)).sum())
    c = P.K_E * float((q[i] * q[j] * erfc(ALPHA * d) / d).sum())
    i, j = sk.T
    d = np.linalg.norm(mic(X[i] - X[j]), axis=1)
    c -= P.K_E * float((q[i] * q[j] * (1 - erfc(ALPHA * d)) / d).sum())
    i, j = f4.T
    d = np.linalg.norm(mic(X[i] - X[j]), axis=1)
    c += P.K_E * float((q[i] * q[j] * (0.5 - (1 - erfc(ALPHA * d))) / d).sum())
    s6 = (sig[i] * sig[j] / d**2) ** 3
    e4 = 0.5 * 4 * np.sqrt(eps[i] * eps[j])
    E["lj14"] = float((e4 * (s6 * s6 - s6)).sum())
    w_14 = float((e4 * (12 * s6 * s6 - 6 * s6)).sum())
    c -= P.K_E * ALPHA / math.sqrt(math.pi) * float((q**2).sum())
    # reciprocal space: S(k) = sum q e^{ik.x}, built from one-dimensional phases
    ph = [
        np.exp(2j * np.pi / L * np.outer(np.arange(-KMAX, KMAX + 1), X[:, a]))
        for a in range(3)
    ]
    rec = 0.0
    nn = np.arange(-KMAX, KMAX + 1)
    for h in range(KMAX + 1):
        qx = q * ph[0][KMAX + h]
        for ky in range(-KMAX, KMAX + 1):
            n2 = h * h + ky * ky + nn**2
            sel = (n2 > 0) & (n2 <= KMAX**2)
            if not sel.any():
                continue
            S = ph[2][sel] @ (qx * ph[1][KMAX + ky])
            k2 = (2 * np.pi / L) ** 2 * n2[sel]
            rec += (1 if h == 0 else 2) * float(
                (np.exp(-k2 / 4 / ALPHA**2) / k2 * np.abs(S) ** 2).sum()
            )
    c += P.K_E * 2 * np.pi / V * rec
    E["coulomb"] = c
    # LJ tail with g(r) = 1 beyond the cutoff
    u, cnt = np.unique(np.c_[sig, eps], axis=0, return_counts=True)
    s6 = (u[:, None, 0] * u[None, :, 0]) ** 3
    e4 = 4 * np.sqrt(u[:, None, 1] * u[None, :, 1]) * cnt[:, None] * cnt[None]
    E["tail"] = float(
        2 * np.pi / V * (e4 * (s6**2 / (9 * RC**9) - s6 / (3 * RC**3))).sum()
    )
    w_tail = float(
        2 * np.pi / V * (e4 * (12 * s6**2 / (9 * RC**9) - 6 * s6 / (3 * RC**3))).sum()
    )
    W = {"bond": w_bond, "lj": w_lj, "lj14": w_14, "coulomb": c, "tail": w_tail}
    return E, W, V, N


res = {}
for r in runs:  # "nvt/T25_s1" (pressure column molecular: not comparable) or "gk/T25_s1a" (trace of the atomic tensor)
    E, W, V, N = evaluate(a1 / f"packages/{r}.ucsys")
    f = open(a1 / f"runs/{r}/out/thermo.tsv")  # noqa: SIM115
    head = f.readline().lstrip("# ").split()
    log = dict(zip(head, map(float, f.readline().split())))
    e = sum(E.values())
    p = (2 * log["kinetic_kjmol"] + sum(W.values())) / (3 * V) * BAR
    res[r] = {
        "E": E,
        "W": W,
        "V": V,
        "N": N,
        "E_printed": e,
        "E_engine": log["potential_kjmol"],
        "rel": e / log["potential_kjmol"] - 1,
        "P_printed_bar": p,
        "P_engine_bar": log["pressure_bar"],
        "P_tail_bar": W["tail"] / 3 / V * BAR,
        "P_kin_bar": 2 * log["kinetic_kjmol"] / 3 / V * BAR,
    }
print(json.dumps(res, indent=1))
