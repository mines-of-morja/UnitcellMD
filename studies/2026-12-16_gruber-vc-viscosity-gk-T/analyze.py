"""Green–Kubo η at 0, 25 and 45 °C with V-1's analysis, unchanged (README §4).

    ucmd-analysis/.venv/bin/python studies/2026-12-16_gruber-vc-viscosity-gk-T/analyze.py [--runs DIR] [--out FILE]

V-1's `analyse_system` leaves out a run that fails the T_com check or has none (#119; README §4: "A run that fails
T_com is left out"). An existing output file is never overwritten: give a new `--out`.
"""
import argparse
import importlib.util
import json
import sys
from pathlib import Path

HERE = Path(__file__).parent.absolute()      # the studies/ path, also through the symbolic link
_spec = importlib.util.spec_from_file_location("v1", HERE.parent / "2026-11-28_v1-viscosity-gk" / "analyze.py")
v1 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(v1)
# η measured: Gruber 2026 SI1 at 1 M. Segments: README §3.
for tag, t0, eta, seg in (("T0", 273.15, 5.3061, 450.0), ("T25", 298.15, 2.83145, 300.0), ("T45", 318.15, 1.94385, 300.0)):
    v1.SYSTEMS[tag] = {"runs": [f"{tag}_s{i}" for i in (1, 2, 3)], "T_K": t0, "skip_ps": 100.0, "segment_ps": seg,
                       "eta_ref_mPa_s": eta, "ref": "gruber2026_si1_eta_rho_ec_dmc_emc_vc (1 M)"}
ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
ap.add_argument("--runs", type=Path, default=HERE / "runs")
ap.add_argument("--out", type=Path, default=HERE / "result" / "viscosity.json")
a = ap.parse_args()
if a.out.exists():
    sys.exit(f"{a.out} exists; results are not overwritten: give a new --out")
a.out.parent.mkdir(exist_ok=True)
res = {tag: v1.analyse_system(tag, a.runs) for tag in ("T0", "T25", "T45")}
a.out.write_text(json.dumps(res, indent=1))
for tag, r in res.items():
    print(tag, {k: r.get(k) for k in ("eta_mPa_s", "eta_sd_mPa_s", "segments", "ratio_to_reference", "lower_bound", "T_com",
                                      "excluded_runs", "missing")})
