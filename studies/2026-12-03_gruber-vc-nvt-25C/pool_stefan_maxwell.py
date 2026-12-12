"""Stefan–Maxwell Đ_ij of the six Gruber segments, pooled at the level of the Onsager matrix
(design docs/design/A8-spectra-and-stefan-maxwell.md §2.4; added 2026-12-08).

    ucmd-analysis/.venv/bin/python pool_stefan_maxwell.py OUT.json FILE.json [FILE.json ...]

FILE.json are `ucmd-analyze stefan-maxwell` results of single segments (same species). The map L → Đ is
nonlinear and has poles, so averaging per-segment Đ (or 1/Đ) is noisy and biased. Here the segment L
matrices are averaged first, projected on Σ M_i L_ij = 0 and mapped once; the uncertainty is a
bootstrap over segments (resample segments with replacement, average L, map), reported as median and
16–84 % interval of Đ_ij and of the friction 1/Đ_ij. Number densities from the species counts and the
mean volume given by --volume-nm3 (the NVT volume).
"""

from __future__ import annotations

import argparse
import itertools
import json
from pathlib import Path

import numpy as np
from ucmd_analysis import constants as c
from ucmd_analysis.stefan_maxwell import project_onsager, stefan_maxwell_from_onsager

COUNTS = {"Li": 91, "PF6": 91, "EC": 374, "DMC": 345, "EMC": 281, "VC": 19}  # composition.py of the study


def lmatrix(doc: dict, names: list[str]) -> np.ndarray:
    n = len(names)
    m = np.empty((n, n))
    for i, j in itertools.product(range(n), range(n)):
        a, b = (names[i], names[j]) if i <= j else (names[j], names[i])
        m[i, j] = doc[f"L_{a}_{b}"]["mean"]
    return m


def dmap(lmat: np.ndarray, conc: np.ndarray, masses: np.ndarray, kt: float) -> np.ndarray:
    lp, _ = project_onsager(lmat, masses)
    return stefan_maxwell_from_onsager(lp, conc, masses, kt)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("out", type=Path)
    ap.add_argument("files", type=Path, nargs="+")
    ap.add_argument("--volume-nm3", type=float, required=True)
    ap.add_argument("--n-boot", type=int, default=4000)
    a = ap.parse_args()
    docs = [json.loads(f.read_text()) for f in a.files]
    meta = docs[0]["_meta"]
    names, masses = meta["species"], np.array(meta["masses_amu"])
    merged = meta.get("merged", {})
    counts = np.array([sum(COUNTS[m] for m in merged.get(s, [s])) for s in names], dtype=float)
    conc = counts / (a.volume_nm3 * c.NM_IN_M**3)
    kt = c.BOLTZMANN_J_PER_K * meta["temperature_K"]
    ls = np.array([lmatrix(d, names) for d in docs])
    central = dmap(ls.mean(axis=0), conc, masses, kt)
    rng = np.random.default_rng(20261208)
    boot = np.array([dmap(ls[rng.integers(0, len(ls), len(ls))].mean(axis=0), conc, masses, kt)
                     for _ in range(a.n_boot)])  # fmt: skip
    out: dict = {"segments": [str(f) for f in a.files], "species": names, "volume_nm3": a.volume_nm3,
                 "n_boot": a.n_boot, "pairs": {}}  # fmt: skip
    for i, j in itertools.combinations(range(len(names)), 2):
        inv = 1.0 / boot[:, i, j]
        lo, med, hi = np.percentile(inv, [16, 50, 84])
        resolved = bool(lo > 0 or hi < 0)
        entry = {"inv_D_central_s_per_m2": float(1 / central[i, j]),
                 "inv_D_median_s_per_m2": float(med), "inv_D_16_84": [float(lo), float(hi)],
                 "friction_resolved": resolved}  # fmt: skip
        if lo > 0:  # Đ positive and finite over the whole interval: report it
            entry |= {"D_central_m2_per_s": float(central[i, j]),
                      "D_16_84_m2_per_s": [float(1 / hi), float(1 / lo)]}  # fmt: skip
        out["pairs"][f"{names[i]}-{names[j]}"] = entry
    a.out.write_text(json.dumps(out, indent=1))
    for k, v in out["pairs"].items():
        d = v.get("D_central_m2_per_s")
        print(f"{k:12s} 1/D 16-84% [{v['inv_D_16_84'][0]:.3g}, {v['inv_D_16_84'][1]:.3g}]"
              + (f"  D = {d:.3g} m2/s [{v['D_16_84_m2_per_s'][0]:.3g}, {v['D_16_84_m2_per_s'][1]:.3g}]" if d else ""))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
