"""SC-7's EMC enthalpy of vaporization at dt -> 0 (ADR 0020, decision 1). Reads only SC-7's own numbers.

    python3 studies/2026-11-28_v3-thermo-consistency/dhvap_dt0.py [OUT.json]

SC-7 step 0 (docs/research/emc-literature/dhvap_baseline.json) has the gas phase with Langevin BAOAB at 1 fs, whose
configurations are at T0, and the liquid with Nose-Hoover at 1 fs and at 0.5 fs, whose slow modes are at
T0 + (2/3) dT_half. The liquid's error goes as dt^2 (V-3 README "Why"), so dt -> 0 is x(0.5) + [x(0.5) - x(1)] / 3.
The SE of the extrapolation propagates the two liquid SEs (the gas SE is common to both and enters once).
"""

from __future__ import annotations

import json
import math
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]


def main() -> None:
    d = json.loads((ROOT / "docs/research/emc-literature/dhvap_baseline.json").read_text())
    a, b = d["liquid_1fs"], d["liquid_0.5fs"]
    zero = b["dh_vap_kjmol"] + (b["dh_vap_kjmol"] - a["dh_vap_kjmol"]) / 3.0
    se = math.hypot(4 / 3 * b["se_kjmol"], 1 / 3 * a["se_kjmol"])
    out = {
        "dh_vap_1fs_nhc_liquid_kjmol": a["dh_vap_kjmol"],
        "dh_vap_0p5fs_nhc_liquid_kjmol": b["dh_vap_kjmol"],
        "dh_vap_dt0_kjmol": zero,
        "dh_vap_dt0_se_kjmol": se,
        "dt0_minus_1fs_kjmol": zero - a["dh_vap_kjmol"],
    }
    text = json.dumps(out, indent=1)
    print(text)
    if len(sys.argv) > 1:
        Path(sys.argv[1]).write_text(text + "\n")


if __name__ == "__main__":
    main()
