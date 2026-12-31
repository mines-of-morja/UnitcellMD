"""Pool the outputs of timeaxis.py. usage: timeaxis_table.py DIR OUT.json

ratio = left/right of the relation in timeaxis.py, summed over all blocks; its error from the scatter
of left - ratio*right over the blocks (solvent molecules only: the ions are too few).
Simpson bias: the 1 ps runs evaluated with every frame and with every second frame.
"""

import json
import sys
from pathlib import Path

import numpy as np

T = ["Tm20", "Tm5", "T10", "T25", "T45"]
res = {}


def ratio(a, b):
    a, b = np.array(a), np.array(b)
    q = a.sum() / b.sum()
    return [float(q), float(np.std(a - q * b, ddof=1) * len(a) ** 0.5 / b.sum())]


def simpson(g, h):
    w = np.ones(len(g))
    w[1:-1:2], w[2:-1:2] = 4, 2
    return h / 3 * float((w * g).sum())


for kind in ("nvt", "gk"):
    allr = []
    for t in T:
        d = [
            json.loads(f.read_text()) for f in sorted(Path(sys.argv[1]).glob(f"{kind}_{t}_s*.json"))
        ]
        if not d:
            continue
        g = [x["groups"]["solvent"] for x in d]
        r = ratio(*(np.concatenate([x[k] for x in g]) for k in ("left_nm2", "right_nm2")))
        row = {"runs": len(d), "frame_ps": d[0]["frame_ps"], "ratio": r}
        if kind == "gk":
            m = np.mean([x["g_nm2_per_ps"] for x in g], 0)
            row["simpson_2ps_over_1ps"] = simpson(m[::2], 2.0) / simpson(m, 1.0)
        res[f"{kind} {t}"] = row
        allr.append(r)
        print(kind, t, row)
    if allr:
        w = np.array([1 / e**2 for _, e in allr])
        res[f"{kind} all"] = [
            float(np.average([q for q, _ in allr], weights=w)),
            float(w.sum() ** -0.5),
        ]
        print(kind, "all", res[f"{kind} all"])
allj = [json.loads(f.read_text()) for f in Path(sys.argv[1]).glob("*.json")]
res["time_minus_step_dt_max_ps"] = max(x["time_minus_step_dt_max_ps"] for x in allj)
res["length_as_run_toml"] = all(x["steps_toml"] == x["last_step"] for x in allj)
print(res["time_minus_step_dt_max_ps"], res["length_as_run_toml"])
Path(sys.argv[2]).write_text(json.dumps(res, indent=1) + "\n")
