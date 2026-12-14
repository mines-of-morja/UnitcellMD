"""One state point of the Gruber campaign: all analyses, one JSON (GRU-1, design §6).

    python analyze_point.py RUN_DIR --temperature-K 298.15 [--thermo GK_RUN_DIR/out/thermo.tsv]

RUN_DIR is the NVT run (runs/<stem>/); the trajectory is RUN_DIR/out/trajectory.h5 and the
result goes to RUN_DIR/result/point.json. The Green-Kubo run is a separate short run, so its
thermo table is given by --thermo. Run it with the ucmd-analysis venv's python.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

from ucmd_analysis.point import analyze_point


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("run_dir", type=Path)
    ap.add_argument("--temperature-K", type=float, required=True)
    ap.add_argument("--thermo", default=None)
    ap.add_argument("--skip-ps", type=float, default=500.0)
    ap.add_argument("--k-max-per-nm", type=float, default=4.0)
    ap.add_argument("--nu-e-cm3-per-mol", type=float, default=None)
    args = ap.parse_args()
    out = analyze_point(
        str(args.run_dir / "out" / "trajectory.h5"),
        args.temperature_K,
        thermo=args.thermo,
        skip_ps=args.skip_ps,
        k_max_per_nm=args.k_max_per_nm,
        nu_e_cm3_per_mol=args.nu_e_cm3_per_mol,
    )
    result = args.run_dir / "result"
    result.mkdir(exist_ok=True)
    (result / "point.json").write_text(json.dumps(out, indent=1) + "\n", encoding="utf-8")
    failed = [k for k, v in out.items() if isinstance(v, dict) and "error" in v]
    print(f"{result / 'point.json'}: {'failed steps: ' + ', '.join(failed) if failed else 'ok'}")


if __name__ == "__main__":
    main()
