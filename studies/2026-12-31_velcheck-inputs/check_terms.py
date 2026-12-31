"""Parameters, single molecules and pairs: the A1 package (read by tools/oracle) against the printed numbers (printed_ff.py).

tools/oracle/.venv/bin/python check_terms.py SOURCES A1/packages/nvt/T25_s1.ucsys OUT.json
"""

import itertools
import json
import sys
import tempfile
from pathlib import Path

import numpy as np

import printed_ff as P

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "tools/oracle"))
import oracle as O

src, pkg, out = sys.argv[1], Path(sys.argv[2]), sys.argv[3]
doc = json.loads((pkg / "system.json").read_text())
X = np.load(pkg / "positions.npy")
L = np.diag(np.array(doc["cell_nm"]))
ff = P.load(src)
SCALE = {"Li": 0.75, "PF6": 0.75}
tmp = Path(tempfile.mkdtemp(dir=Path(src)))

# instances, made whole (minimum image from atom to bonded neighbour is not needed: molecules are smaller than L/2)
inst, off = {}, 0
for c in doc["components"]:
    n = len(doc["molecule_types"][c["molecule_type"]]["atoms"])
    v = X[off : off + n * c["count"]].reshape(c["count"], n, 3)
    v = v - L * np.round((v - v[:, :1]) / L)
    inst[c["molecule_type"]] = v
    off += n * c["count"]


def write(names, xs):
    d = tmp / ("_".join(names) + ".ucsys")
    d.mkdir(exist_ok=True)
    new = dict(
        doc,
        cell_nm=None,
        periodicity=[False] * 3,
        atom_count=sum(map(len, xs)),
        components=[{"molecule_type": n, "count": 1} for n in names],
    )
    (d / "system.json").write_text(json.dumps(new))
    np.save(d / "positions.npy", np.concatenate(xs))
    return d


def order(name):
    """package index of each printed atom."""
    at = [a["name"] for a in doc["molecule_types"][name]["atoms"]]
    if name != "EC":
        return np.arange(len(at))  # same order as the generated files
    return np.array(
        [
            next(
                i
                for i, a in enumerate(at)
                if int("".join(ch for ch in a if ch.isdigit())) == k + 1
            )
            for k in range(len(at))
        ]
    )


rep = {"parameters": {}, "single": {}, "pairs": {}}
for name, m in ff.items():
    t = doc["molecule_types"][name]
    o = order(name)
    a = [t["atoms"][i] for i in o]
    lj = [doc["forcefield"]["atom_types"][x["type"]] for x in a]
    s = SCALE.get(name, 1.0)
    dq = np.abs(np.array([x["charge_e"] for x in a]) - s * m.q)
    ds = np.abs(np.array([x["sigma_nm"] for x in lj]) / m.sig - 1)
    de = np.abs(np.array([x["epsilon_kjmol"] for x in lj]) / m.eps - 1)
    dm = np.abs(np.array([x["mass_amu"] for x in a]) - m.mass)
    ex, p14 = P.path_pairs(m)
    inv = np.argsort(o)
    key = lambda q: min(tuple(q), tuple(q)[::-1])
    tors = [key([int(inv[i]) for i in d["atoms"]]) for d in t.get("dihedrals", [])]
    printed = [key(r[:4]) for r in (*m.fourier, *m.rb)]
    nt = {}
    for q in printed:
        nt[key(q[1:3])] = nt.get(key(q[1:3]), 0) + 1
    rep["parameters"][name] = {
        "charge_scale": s,
        "net_charge": float(s * m.q.sum()),
        "max_dq": float(dq.max()),
        "max_rel_dsigma": float(ds.max()),
        "max_rel_deps": float(de.max()),
        "max_dmass": float(dm.max()),
        "n_bonds": [len(m.bonds), len(t.get("bonds", []))],
        "n_angles": [len(m.angles), len(t.get("angles", []))],
        "n_torsions": [len(printed), len(tors)],
        "torsion_lists_equal": sorted(tors) == sorted(printed),
        "duplicate_torsions": len(tors) - len(set(tors)),
        "n_impropers": [len(m.impropers), len(t.get("impropers", []))],
        "n_14": len(p14),
        "torsions_per_bond": {f"{i}-{j}": k for (i, j), k in nt.items()},
    }
    if hasattr(m, "pairs_printed"):
        rep["parameters"][name]["14_list_equals_printed"] = m.pairs_printed == sorted(
            p14
        )
    worst = {}
    for r in range(min(5, len(inst[name]))):
        x = inst[name][r]
        e1 = P.single(m, x[o], s)
        top = O.load_topology(write([name], [x]))
        assert len(top.pairs14) == len(p14) and len(top.excluded) == len(ex)
        e2 = O.energy_terms(O.molecular_system(top), top.positions_nm)
        for k, v in e1.items():
            d = abs(v - e2[k])
            w = worst.setdefault(
                k, {"printed": v, "package": e2[k], "abs": d, "rel": 0.0}
            )
            rel = d / abs(v) if abs(v) > 1e-3 else 0.0
            if d >= w["abs"]:
                worst[k] = {
                    "printed": v,
                    "package": e2[k],
                    "abs": d,
                    "rel": max(rel, w["rel"]),
                }
    rep["single"][name] = worst

names = list(ff)
for a, b in itertools.combinations_with_replacement(names, 2):
    A, B = inst[a], inst[b]
    ca, cb = A.mean(1), B.mean(1)
    d = ca[:, None] - cb[None]
    sh = L * np.round(d / L)
    r = np.linalg.norm(d - sh, axis=2)
    if a == b:
        np.fill_diagonal(r, 9e9)
    i, j = np.unravel_index(r.argmin(), r.shape)
    xa, xb = A[i], B[j] + sh[i, j]
    c, v = P.pair(
        ff[a], xa[order(a)], SCALE.get(a, 1), ff[b], xb[order(b)], SCALE.get(b, 1)
    )

    def en(nm, xs):
        top = O.load_topology(write(nm, xs))
        return O.energy_terms(O.molecular_system(top), top.positions_nm)

    e, ea, eb = en([a, b], [xa, xb]), en([a], [xa]), en([b], [xb])
    c2, v2 = (e[k] - ea[k] - eb[k] for k in ("coulomb", "lj"))
    rep["pairs"][f"{a}-{b}"] = {
        "r_nm": float(r[i, j]),
        "coulomb": [c, c2],
        "lj": [v, v2],
        "rel": [abs(c2 / c - 1), abs(v2 / v - 1)],
    }
Path(out).write_text(json.dumps(rep, indent=1))
for n, p in rep["parameters"].items():
    print(n, {k: v for k, v in p.items() if k != "torsions_per_bond"})
print(
    "worst single-molecule rel",
    max((w["rel"], n, k) for n, s in rep["single"].items() for k, w in s.items()),
)
print(
    "worst single-molecule abs",
    max((w["abs"], n, k) for n, s in rep["single"].items() for k, w in s.items()),
)
print("worst pair rel", max((max(p["rel"]), n) for n, p in rep["pairs"].items()))
for n, s in rep["single"].items():
    print(
        n, {k: (round(w["printed"], 5), round(w["package"], 5)) for k, w in s.items()}
    )
