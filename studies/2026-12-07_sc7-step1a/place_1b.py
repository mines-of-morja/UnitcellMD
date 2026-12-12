"""Place SC-7 step 1b from step 1a's result, by the rule fixed in README "Step 1b placement" before the liquids ran.

    python3 studies/2026-12-07_sc7-step1a/place_1b.py result/step1a.json result/place_1b.json

Design §6 item 1: step 1b is one sigma point, s_sigma = 0.98, at the s_eps of step 1a's interpolation (where dH_vap meets
its target). Design §4 item 3: if the solution lies outside the map or the map is visibly non-linear, one more map point
is added first. Writes {"go": bool, "s_eps": ..., "s_sigma": 0.98, "reason": ...}; standard library only.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

S_SIGMA_1B = 0.98  # design §6 item 1
NONLINEAR_LIMIT = 0.02  # README "Step 1b placement": |linear - quadratic| crossing in s_eps above this stops the chain
S_EPS_DIGITS = 3


def place(step1a: dict) -> dict:
    lin = step1a["s_eps_at_dh_target"]["linear"]
    quad = step1a["s_eps_at_dh_target"]["quadratic"]
    if lin is None:
        return {
            "go": False,
            "reason": "dH_vap target not reached inside the map s_eps 0.70-1.00: add a map point first",
        }
    if quad is not None and abs(lin - quad) > NONLINEAR_LIMIT:
        return {
            "go": False,
            "reason": f"visibly non-linear: linear {lin:.4f} vs quadratic {quad:.4f} differ by more than {NONLINEAR_LIMIT}",
            "s_eps_linear": lin,
            "s_eps_quadratic": quad,
        }
    return {
        "go": True,
        "s_eps": round(lin, S_EPS_DIGITS),
        "s_sigma": S_SIGMA_1B,
        "s_eps_linear": lin,
        "s_eps_quadratic": quad,
        "reason": "linear crossing of dH_vap(s_eps) with 40.5 kJ/mol inside the map; quadratic agrees within the limit",
    }


def main(src: str, out: str) -> int:
    decision = place(json.loads(Path(src).read_text()))
    Path(out).write_text(json.dumps(decision, indent=1) + "\n")
    print(json.dumps(decision))
    return 0


if __name__ == "__main__":
    sys.exit(main(*sys.argv[1:3]))
