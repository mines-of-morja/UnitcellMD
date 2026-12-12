"""All peaks of the model VDOS, bound vs free (post-hoc table, README §4 deviation).

The band windows of analyze.py were fixed before the run from the experimental band positions.
Several model bands lie outside them (C=O near 1610 cm⁻¹ instead of 1750-1800), so this script
lists every local maximum of the free spectrum above a relative height and pairs it with the
nearest local maximum of the bound spectrum within MATCH_CM1. Input: result/vdos.json (pooled
class spectra); no window-wise uncertainty, the grid step is (nu[1] - nu[0]) after 8x padding.

    peaks.py result/vdos.json result/peaks.json
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np

MIN_REL = 0.15  # local maxima below 15 % of the spectrum's maximum are not listed
MATCH_CM1 = 15.0  # a bound peak farther than this from the free peak counts as unmatched


def local_maxima(nu: np.ndarray, s: np.ndarray, min_rel: float) -> list[float]:
    """Parabola vertices of the strict local maxima of s above min_rel · max(s)."""
    out = []
    for k in range(1, len(s) - 1):
        if s[k] > s[k - 1] and s[k] > s[k + 1] and s[k] >= min_rel * s.max():
            den = s[k - 1] - 2.0 * s[k] + s[k + 1]
            off = 0.0 if den == 0 else 0.5 * (s[k - 1] - s[k + 1]) / den
            out.append(float(nu[k] + off * (nu[1] - nu[0])))
    return out


def pair(free: list[float], bound: list[float], match: float) -> list[dict]:
    rows = []
    for f in free:
        b = min(bound, key=lambda x: abs(x - f)) if bound else None
        ok = b is not None and abs(b - f) <= match
        rows.append({"free_cm1": f, "bound_cm1": b if ok else None, "shift_cm1": b - f if ok else None})
    return rows


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("vdos", type=Path)
    ap.add_argument("out", type=Path)
    a = ap.parse_args()
    doc = json.loads(a.vdos.read_text())
    res = {"source": str(a.vdos), "min_rel": MIN_REL, "match_cm1": MATCH_CM1, "species": {}}
    for sp, v in doc["species"].items():
        s = v["spectrum"]
        nu = np.asarray(s["nu_cm1"])
        f, b = np.asarray(s["free"]), np.asarray(s["bound"])
        rows = pair(local_maxima(nu, f, MIN_REL), local_maxima(nu, b, MIN_REL), MATCH_CM1)
        res["species"][sp] = {"grid_cm1": float(nu[1] - nu[0]), "peaks": rows}
        txt = " ".join(
            f"{r['free_cm1']:.0f}" + (f"({r['shift_cm1']:+.1f})" if r["shift_cm1"] is not None else "(-)")
            for r in rows
        )
        print(f"{sp:4s} {txt}")
    a.out.write_text(json.dumps(res, indent=1))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
