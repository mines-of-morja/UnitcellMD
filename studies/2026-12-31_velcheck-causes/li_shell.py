"""How many molecules of each solvent sit at Li+ in M1's 1 M Gruber box, and what share of each solvent is bound.

    ucmd-analysis/.venv/bin/python studies/2026-12-31_velcheck-causes/li_shell.py DATA
DATA: the data folder of studies/2026-12-21_gruber-m1-control-A1. 60 frames of each 30 ns NVT run at 25 C, after 1 ns.
Bound: carbonyl O within 0.28 nm of a Li+, the distance used in studies/2026-11-24_parameter-sensitivity-1M.
Writes li_shell.json. Seconds.
"""

import json
import sys
from pathlib import Path

import h5py
import numpy as np

HERE = Path(__file__).resolve().parent
CUT_NM = 0.28
N_FRAMES = 60


def labels(doc):
    """Species and site label of every atom; the carbonyl O (one bond) is 'Oc'."""
    species, site = [], []
    for comp in doc["components"]:
        mol = doc["molecule_types"][comp["molecule_type"]]
        degree = np.zeros(len(mol["atoms"]), int)
        for b in mol.get("bonds") or []:
            for i in b["atoms"] if isinstance(b, dict) else b[:2]:
                degree[i] += 1
        one = [
            "Oc" if a["element"] == "O" and degree[i] == 1 else a["element"]
            for i, a in enumerate(mol["atoms"])
        ]
        species += [comp["molecule_type"]] * (len(one) * comp["count"])
        site += one * comp["count"]
    return np.array(species), np.array(site)


def contacts(a, b, box):
    d = a[:, None] - b[None]
    d -= box * np.round(d / box)
    return (d**2).sum(-1) < CUT_NM**2


def main():
    data = Path(sys.argv[1])
    out = {"cut_nm": CUT_NM, "replicas": []}
    for r in (1, 2, 3):
        doc = json.loads((data / f"packages/nvt/T25_s{r}.ucsys/system.json").read_text())
        species, site = labels(doc)
        box = np.diag(np.array(doc["cell_nm"]))
        count = {c["molecule_type"]: c["count"] for c in doc["components"]}
        per_li = {s: [] for s in ("EC", "DMC", "EMC", "VC")}
        share = {s: [] for s in per_li}
        with h5py.File(data / f"runs/nvt/T25_s{r}/out/trajectory.h5", "r") as fh:
            x_all = fh["particles/all/position/value"]
            for k in np.linspace(500, x_all.shape[0] - 1, N_FRAMES).astype(int):
                x = x_all[k].astype(float)
                li = x[species == "Li"]
                for s, found in per_li.items():
                    hit = contacts(li, x[(species == s) & (site == "Oc")], box)
                    found.append(hit.sum() / len(li))
                    share[s].append(hit.any(axis=0).sum() / count[s])
        out["replicas"].append(
            {
                "count": count,
                "per_Li": {s: float(np.mean(v)) for s, v in per_li.items()},
                "bound_share": {s: float(np.mean(v)) for s, v in share.items()},
            }
        )
    for key in ("per_Li", "bound_share"):
        v = {s: [rep[key][s] for rep in out["replicas"]] for s in out["replicas"][0][key]}
        out[key] = {
            s: [float(np.mean(a)), float(np.std(a, ddof=1) / np.sqrt(3))] for s, a in v.items()
        }
    (HERE / "li_shell.json").write_text(json.dumps(out, indent=1) + "\n")
    print(json.dumps({k: out[k] for k in ("per_Li", "bound_share")}, indent=1))


if __name__ == "__main__":
    main()
