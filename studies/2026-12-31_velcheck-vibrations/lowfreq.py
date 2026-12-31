"""E6: the 0 to 200 cm-1 part of the dense run (60 ps, 25 C).

    lowfreq.py C_DIR OUT.json         (C_DIR: c_<species>.npz of spectrum.py)

centre = velocity spectrum of the centres of mass, rotation = the rest of the rigid motion, both per molecule, in cm-1:
maximum (3-bin smoothing, zero bin left out), median, and rms frequency below 600 cm-1 (sqrt<nu^2>, the mean curvature of the cage).
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np


def describe(nu, s):
    y = np.convolve(s, np.ones(3) / 3, "same")
    y[0] = 0
    k = nu < 600
    c = np.cumsum(s[k]) / s[k].sum()
    return {
        "max": float(nu[k][y[k].argmax()]),
        "median": float(np.interp(0.5, c, nu[k])),
        "rms": float(np.sqrt((nu[k] ** 2 * s[k]).sum() / s[k].sum())),
    }


def main() -> int:
    d, out = Path(sys.argv[1]), sys.argv[2]
    res: dict = {}
    for sp in ("EC", "DMC", "EMC", "VC", "PF6", "Li"):
        with np.load(d / f"c_{sp}.npz", allow_pickle=True) as z:
            nu = z["nu"]
            part = {"centre": "total_Li"} if sp == "Li" else {"centre": "com", "rotation": "rot"}
            res[sp] = {}
            for name, key in part.items():
                r = describe(nu, z[key].mean(0))
                b = [describe(nu, x) for x in z[key]]
                r["se_rms"] = float(np.std([q["rms"] for q in b], ddof=1) / len(b) ** 0.5)
                r["max_of_blocks"] = [round(q["max"], 1) for q in b]
                res[sp][name] = r
                print(sp, name, {k: (round(v, 1) if isinstance(v, float) else v) for k, v in r.items()})
    res["bin_cm1"] = float(nu[1] - nu[0])
    Path(out).write_text(json.dumps(res, indent=1))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
