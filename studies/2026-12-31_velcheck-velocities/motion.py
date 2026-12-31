"""Correlation functions of one reduced trajectory (reduce.py). Definitions: MOTION.md section 1.

usage: motion.py RED.npz OUT.json [CUTS.json]      without CUTS.json: only g(r) of the solvent centres
All functions are averages over time origins and molecules on a logarithmic grid of lags.
"""

import json
import sys
from pathlib import Path

import numpy as np

CUT_O = {
    "EC": 0.3425,
    "DMC": 0.3525,
    "EMC": 0.3525,
    "VC": 0.3125,
}  # structure_s1_b.json, first minima
CUT_P = 0.4675
SOLV = ("EC", "DMC", "EMC")
PAIRS = [(a, b) for i, a in enumerate(SOLV) for b in SOLV[i:]]


def lags(n):
    g = [1, 2, 3, 4, 5, 7]
    while g[-1] * 1.415 < n / 2.5:
        g.append(round(g[-1] * 1.415))
    return g


def dist2(a, b, box):
    d = a[..., :, None, :] - b[..., None, :, :]
    d -= box * np.round(d / box)
    return (d**2).sum(-1)


def contacts(a, b, box, cut2):
    """h(frame, i, j) for every frame; cut2 per j."""
    return np.concatenate([dist2(a[k : k + 100], b[k : k + 100], box[k : k + 100, None, None]) < cut2
                           for k in range(0, len(a), 100)])  # fmt: skip


def shells(X, box, kind, nbin=300):
    """g(r) of the molecule centres for every pair of solvent species, 60 frames."""
    out, edges = {}, np.linspace(0, 1.5, nbin + 1)
    vol = 4 / 3 * np.pi * np.diff(edges**3)
    fr = np.linspace(0, len(X) - 1, 60).astype(int)
    for a, b in PAIRS:
        ia, ib = np.flatnonzero(kind == a), np.flatnonzero(kind == b)
        h = 0
        for f in fr:
            r = np.sqrt(dist2(X[f, ia], X[f, ib], box[f]))
            h = h + np.histogram(r[r > 1e-6], edges)[0] / (len(ia) * (len(ib) - (a == b)) * vol / box[f].prod())  # fmt: skip
        out[f"{a}-{b}"] = (h / len(fr)).tolist()
    return {"r_nm": (0.5 * (edges[1:] + edges[:-1])).tolist(), "g": out}


def main(red, out, cuts=None):
    z = np.load(red)
    X, box, name, solv, dt = z["X"], z["L"].astype("f4"), z["name"], z["solv"], float(z["dt"])
    kind = name[solv]
    if cuts is None:
        Path(out).write_text(json.dumps(shells(X[:, solv], box, kind)))
        return
    cuts = json.loads(Path(cuts).read_text())["cut_nm"]
    n = len(X)
    L = lags(n)
    res = {
        "lag_ps": [j * dt for j in L],
        "frames": n,
        "motion": {},
        "contact": {},
        "bound_share": {},
    }
    species = [s for s in ("Li", "PF6", *SOLV, "VC") if (name == s).any()]
    li, p6 = np.flatnonzero(name == "Li"), np.flatnonzero(name == "PF6")
    bound = None
    if len(li):
        O = z["O"]
        c2 = np.array([CUT_O[k] for k in kind], "f4") ** 2
        h = contacts(X[:, li], O, box, c2)
        bound = h.any(1)  # frame, solvent molecule
        hp = contacts(X[:, li], X[:, p6], box, CUT_P**2)
        groups = {s: h[:, :, kind == s] for s in SOLV if (kind == s).any()} | {"PF6": hp}
        for s, hh in groups.items():
            q = hh.mean()
            hh = hh.reshape(n, -1)
            hh = hh[:, hh.any(0)]
            c = [float((hh[j:] & hh[:-j]).sum() / hh[: n - j].sum()) for j in L]
            res["contact"]["Li-" + s] = {
                "c": c,
                "chance": float(q),
                "per_Li": float(q * (groups[s].shape[2])),
            }
        res["bound_share"] = {
            s: float(bound[:, kind == s].mean()) for s in SOLV if (kind == s).any()
        }
        del h, hp, groups
    pos = np.full(len(name), -1)
    pos[solv] = np.arange(len(solv))
    U = z["U"]
    for s in species:
        w = np.flatnonzero(name == s)
        sol = s in SOLV
        r = {k: [] for k in ("msd", "alpha2", "top10", "C1", "C2")}
        r |= {f"{q}_{b}": [] for q in ("msd", "C2", "n") for b in ("free", "bound")}
        for j in L:
            o = np.arange(0, n - j, max(1, (n - j) // 1500))
            d2 = ((X[o + j][:, w] - X[o][:, w]).astype("f8") ** 2).sum(-1)
            m = d2.mean()
            r["msd"].append(float(m))
            r["alpha2"].append(float(0.6 * (d2**2).mean() / m**2 - 1))
            f = np.sort(d2.ravel())
            r["top10"].append(float(f[int(0.9 * f.size) :].sum() / f.sum()))
            if not (sol or s == "VC"):
                continue
            c = (U[o + j][:, pos[w]] * U[o][:, pos[w]]).sum(-1).astype("f8")
            r["C1"].append(float(c.mean()))
            r["C2"].append(float((1.5 * c**2 - 0.5).mean()))
            if bound is None:
                continue
            b0, b1 = bound[o][:, pos[w]], bound[o + j][:, pos[w]]
            for key, sel in (("free", ~b0 & ~b1), ("bound", b0 & b1)):
                k = int(sel.sum())
                r[f"n_{key}"].append(k)
                r[f"msd_{key}"].append(float(d2[sel].mean()) if k else None)
                r[f"C2_{key}"].append(float((1.5 * c[sel] ** 2 - 0.5).mean()) if k else None)
        res["motion"][s] = {k: v for k, v in r.items() if v}
    org = np.linspace(0, n - L[-1] - 1, 50).astype(int)
    xs = X[:, solv]
    acc = {
        p: [0, np.zeros(len(L)), 0] for p in PAIRS if (kind == p[0]).any() and (kind == p[1]).any()
    }
    idx = {s: np.flatnonzero(kind == s) for s in SOLV}
    for o in org:
        for (a, b), store in acc.items():
            h0 = dist2(xs[o, idx[a]], xs[o, idx[b]], box[o]) < cuts[f"{a}-{b}"] ** 2
            if a == b:
                np.fill_diagonal(h0, False)
            i, k = np.nonzero(h0)
            store[0] += len(i)
            store[2] += h0.size - (len(idx[a]) if a == b else 0)
            for q, j in enumerate(L):
                d = xs[o + j, idx[a][i]] - xs[o + j, idx[b][k]]
                d -= box[o + j] * np.round(d / box[o + j])
                store[1][q] += ((d**2).sum(-1) < cuts[f"{a}-{b}"] ** 2).sum()
    for (a, b), (n0, c, tot) in acc.items():
        res["contact"][f"{a}-{b}"] = {"c": (c / n0).tolist(), "chance": n0 / tot, "neighbours": n0 / len(org) / len(idx[a])}  # fmt: skip
    Path(out).write_text(json.dumps(res))
    print(out, n, "frames; bound share", res["bound_share"])


main(*sys.argv[1:4])
