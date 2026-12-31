"""Part 7: how often does an ester torsion of DMC go from cis to trans, counted and estimated?

    jumps.py CONF_DIR A_MODES.json QM_SCAN.json OUT.json      (CONF_DIR: files of conformers_md.py, <T>_s<k>.json)

Counted: a molecule that is trans somewhere but not at the start has jumped at least once. Error: exact Poisson 95 % limits.
Estimated: harmonic transition-state theory with the gas-phase barrier, 4 paths (two torsions, two directions):
rate = 4 (w/2pi) exp(-E/kT); w: lowest and highest mode of DMC below 300 cm-1 (way A), given as a range. No friction, no liquid.
"""

from __future__ import annotations

import glob
import json
import math
import sys
from pathlib import Path

import numpy as np

R = 0.008314463
C_CM = 2.99792458e10
TEMP = {"Tm20": 253.15, "Tm5": 268.15, "T10": 283.15, "T25": 298.15, "T45": 318.15}


def poisson_limits(n):
    """Exact 95 % limits of a Poisson mean, by bisection on the cumulative sum."""

    def cdf(k, mu):
        return sum(math.exp(-mu) * mu**i / math.factorial(i) for i in range(k + 1))

    def solve(f, lo, hi):
        for _ in range(200):
            mid = (lo + hi) / 2
            lo, hi = (mid, hi) if f(mid) > 0 else (lo, mid)
        return lo

    low = 0.0 if n == 0 else solve(lambda mu: cdf(n - 1, mu) - 0.975, 0, 100)
    return low, solve(lambda mu: cdf(n, mu) - 0.025, 0, 100)


def main() -> int:
    conf, modes, qm, out = sys.argv[1:5]
    mm = json.loads(Path("result/torsion_scan_mm.json").read_text())["DMC C-O-C=O (cis 0, trans 180)"]["E_kjmol"]
    pts = json.loads(Path(qm).read_text())["points"]["primary"].values()
    e = np.array([p["opt"]["energy_hartree"] for p in sorted(pts, key=lambda p: p["phi_deg"])]) * 2625.4996
    barrier = {"M1": max(mm), "QM": float((e - e[0]).max())}
    nu = [f for f in json.loads(Path(modes).read_text())["molecules"]["DMC"]["nu_cm1"] if 1 < f < 300]
    nu = [min(nu), max(nu)]
    res = {}
    est_25 = {"QM": [1e6 / (4 * f * C_CM * math.exp(-barrier["QM"] / R / 298.15)) for f in nu[::-1]]}
    for name, t in TEMP.items():
        fw = start = 0
        us = 0.0
        frac = []
        for f in sorted(glob.glob(f"{conf}/{name}_s*.json")):
            d = json.loads(Path(f).read_text())
            v = [d["DMC methyl a"], d["DMC methyl b"]]
            fw += sum(q["molecules_ever_trans"] - q["trans_at_start"] for q in v)
            start += sum(q["trans_at_start"] for q in v)
            us += v[0]["molecules"] * v[0]["ns"] / 1000
            frac.append(sum(q["trans"] for q in v))
        lo, hi = poisson_limits(fw)
        est = {k: [1e6 / (4 * f * C_CM * math.exp(-b / R / t)) for f in nu[::-1]] for k, b in barrier.items()}
        if fw:  # by how much the liquid lowers the barrier of M1, from count against estimate (middle of the prefactors)
            drop = R * t * math.log(math.sqrt(est["M1"][0] * est["M1"][1]) * fw / us)
            est["barrier_drop_kjmol"] = drop
            est["QM_with_that_drop"] = [x * math.exp(-drop / R / 298.15) for x in est_25["QM"]]
        res[name] = {
            "T_K": t,
            "molecule_us": us,
            "forward_jumps": fw,
            "trans_at_start": start,
            "limits95": [lo, hi],
            "trans": float(np.mean(frac)),
            "us_per_jump": us / fw if fw else None,
            "tst_us": est,
        }
        print(name, res[name])
    Path(out).write_text(json.dumps({"nu_cm1": nu, "barrier_kjmol": barrier, "temperatures": res}, indent=1))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
