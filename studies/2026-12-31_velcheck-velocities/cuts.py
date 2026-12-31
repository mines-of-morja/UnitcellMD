"""First minimum of the centre-centre g(r) after its highest peak: cut-offs of the solvent neighbours.

usage: cuts.py OUT.json GR1.json GR2.json ...  (mean of the replicas, running mean over 0.025 nm)
"""

import json
import sys
from pathlib import Path

import numpy as np

d = [json.loads(Path(f).read_text()) for f in sys.argv[2:]]
r = np.array(d[0]["r_nm"])
res = {"cut_nm": {}, "peak_nm": {}, "g_peak": {}, "g_min": {}, "replicas": len(d)}
for k in d[0]["g"]:
    g = np.convolve(np.mean([x["g"][k] for x in d], 0), np.ones(5) / 5, "same")
    i = int(np.argmax(np.where(r < 0.75, g, 0)))
    j = i + int(np.argmin(g[i : np.searchsorted(r, 1.05)]))
    for key, v in (("cut_nm", r[j]), ("peak_nm", r[i]), ("g_peak", g[i]), ("g_min", g[j])):
        res[key][k] = round(float(v), 4)
Path(sys.argv[1]).write_text(json.dumps(res, indent=1) + "\n")
print(res)
