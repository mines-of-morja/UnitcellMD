"""Green–Kubo η of the Gruber electrolyte with V-1's analysis, unchanged (README §2–§4).

    ucmd-analysis/.venv/bin/python studies/2026-12-08_gruber-vc-viscosity-gk/analyze.py --out result/viscosity.json

Imports `../2026-11-28_v1-viscosity-gk/analyze.py` and runs its `analyse_system` on this study's runs with the
segmenting of README §3 (skip 100 ps, segments of 300 ps) and the reference of README §4. Runs that are not finished
are used as far as they go (their complete segments); the output says how many segments entered. A run that fails
the T_com check of README §3, or has none (no trajectory.h5), is left out and listed in `excluded_runs` (#119).
"""

import argparse
import importlib.util
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
_spec = importlib.util.spec_from_file_location("v1", HERE.parent / "2026-11-28_v1-viscosity-gk" / "analyze.py")
v1 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(v1)

ETA_EXP_MPA_S = 2.831  # Gruber 2026 SI1, 25 °C, 1 M: the value of summary_260412 (ledger gruber2026_si1_eta_rho_ec_dmc_emc_vc)
v1.SYSTEMS["gruber"] = {
    "runs": ["s1", "s2", "s3"], "T_K": 298.15, "skip_ps": 100.0, "segment_ps": 300.0,
    "eta_ref_mPa_s": ETA_EXP_MPA_S, "ref": "gruber2026_si1_eta_rho_ec_dmc_emc_vc (1 M, 25 C)",
}  # fmt: skip


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--runs", type=Path, default=HERE / "runs")
    ap.add_argument("--out", type=Path, default=HERE / "result" / "viscosity.json")
    a = ap.parse_args()
    res = v1.analyse_system("gruber", a.runs)
    a.out.parent.mkdir(exist_ok=True)
    a.out.write_text(json.dumps(res, indent=1))
    print(json.dumps({k: res.get(k) for k in ("eta_mPa_s", "eta_sd_mPa_s", "segments", "t_cut_ps",
                                              "ratio_to_reference", "lower_bound", "excluded_runs", "missing")}))  # fmt: skip
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
