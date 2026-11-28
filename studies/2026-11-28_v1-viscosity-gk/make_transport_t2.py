"""The `--transport` input of analyze.py from trial T2's three M1 runs (the D values of Jo's feedback table).

    ucmd-analysis/.venv/bin/python studies/2026-11-28_v1-viscosity-gk/make_transport_t2.py OUT.json

Mean D(Li⁺) and D(PF₆⁻) over the runs (`reported_only` of docs/research/trials/T2/t2_result.json; uncorrected, NPT),
and the ion-pair density from each run's mean density and the box mass of this study's M1 package. T2 has no
collective κ, so κ/κ_NE is left out. Units: m²/s, m⁻³.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "ucmd-analysis" / "src"))
from ucmd_analysis import constants as c

N_PAIRS = 47  # LiPF6 in the 7036-atom box (the package's components)


def main() -> int:
    t2 = json.loads((ROOT / "docs/research/trials/T2/t2_result.json").read_text())
    runs = [r for r in t2["runs"].values() if r["model"] == "M1"]
    doc = json.loads((HERE / "packages/m1_s1.ucsys/system.json").read_text())
    counts = {comp["molecule_type"]: comp["count"] for comp in doc["components"]}
    if counts.get("Li") != N_PAIRS or counts.get("PF6") != N_PAIRS:
        raise SystemExit(f"unexpected composition {counts}")
    mass_amu = sum(
        comp["count"] * sum(a["mass_amu"] for a in doc["molecule_types"][comp["molecule_type"]]["atoms"])
        for comp in doc["components"]
    )
    rho = np.mean([r["density"]["density_g_cm3"]["mean"] for r in runs])  # g/cm3
    volume_m3 = mass_amu * c.AMU_IN_G / rho * 1e-6
    out = {
        "source": "trial T2, model M1, three NPT runs, reported_only (docs/research/trials/T2/t2_result.json)",
        "D_li_m2_s": float(np.mean([r["reported_only"]["D_Li_m2_per_s"]["mean"] for r in runs])),
        "D_pf6_m2_s": float(np.mean([r["reported_only"]["D_PF6_m2_per_s"]["mean"] for r in runs])),
        "kappa_NE_reported_S_m": float(np.mean([r["reported_only"]["kappa_NE_S_per_m"]["mean"] for r in runs])),
        "pairs_per_m3": N_PAIRS / volume_m3,
        "density_g_cm3": float(rho),
        "counts": counts,
    }
    Path(sys.argv[1]).write_text(json.dumps(out, indent=1) + "\n")
    print(json.dumps(out, indent=1))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
