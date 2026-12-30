"""Apply README §4 to temperatures.tsv: python read_test.py OUT_DIR [--skip-ps 500]. Writes OUT_DIR/result.json."""

import argparse
import json
from pathlib import Path

import numpy as np

from motion import block_mean

ap = argparse.ArgumentParser(description=__doc__)
ap.add_argument("out", type=Path)
ap.add_argument("--skip-ps", type=float, default=500.0)
a = ap.parse_args()
info = json.loads((a.out / "run.json").read_text())
d = np.loadtxt(a.out / "temperatures.tsv")
names = (a.out / "temperatures.tsv").read_text().splitlines()[0].lstrip("# ").split("\t")
d = d[d[:, 0] * info["dt_ps"] > a.skip_ps]
res = {"run": info, "used_ps": len(d) * (d[1, 0] - d[0, 0]) * info["dt_ps"]}
for k, name in enumerate(names[1:], start=1):
    res[name] = dict(zip(("mean", "se"), block_mean(d[:, k]), strict=True))
res["potential_kjmol_per_molecule"] = {k: v / info["molecules"] for k, v in res["potential_kjmol"].items()}
off, se = res["centres_K"]["mean"] - info["target_K"], res["centres_K"]["se"]
if abs(off) <= max(2 * se, 1.0):
    reading = "confirmed: the centres are at the target, so the dual Nose-Hoover scheme causes the offset"
elif off > 3.0:
    reading = "refuted: the centres are too warm with a Langevin thermostat as well"
else:
    reading = "undecided: extend the run once, to 5 ns"
res |= {"centres_minus_target_K": off, "reading": reading}
(a.out / "result.json").write_text(json.dumps(res, indent=1) + "\n")
print(json.dumps(res, indent=1))
