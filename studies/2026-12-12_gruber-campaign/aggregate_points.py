"""Cross-point fits of the Gruber campaign from all runs/*/result/point.json (GRU-1, §6.9).

    python aggregate_points.py --runs runs --temperature-K 298.15 [--glob 'm1_c*_n*_s*']
                               [--salt-molar-mass 151.9]

c is read from the run name m1_c<100 c>_n<carbonates>_s<replica> (make_recipes.stem). All points
must be at one temperature. Writes result/aggregate_<T>K.json next to this script.
"""

from __future__ import annotations

import argparse
import json
import re
from pathlib import Path

from ucmd_analysis.campaign import aggregate


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--runs", type=Path, default=Path("runs"))
    ap.add_argument("--temperature-K", type=float, required=True)
    ap.add_argument("--glob", default="m1_c*_n*_s*")
    ap.add_argument("--salt-molar-mass", type=float, default=None, help="g/mol, for nu_e")
    args = ap.parse_args()
    points = []
    for run in sorted(args.runs.glob(args.glob)):
        found = re.match(r"m1_c(\d+)_n\d+_s\d+$", run.name)
        file = run / "result" / "point.json"
        if found and file.exists():
            points.append((int(found.group(1)) / 100.0, json.loads(file.read_text("utf-8"))))
    if not points:
        raise SystemExit(f"no point.json under {args.runs}/{args.glob}/result")
    out = aggregate(points, salt_molar_mass_g_mol=args.salt_molar_mass)
    out["temperature_K"] = args.temperature_K
    target = Path(__file__).parent / "result" / f"aggregate_{args.temperature_K:g}K.json"
    target.parent.mkdir(exist_ok=True)
    target.write_text(json.dumps(out, indent=1) + "\n", encoding="utf-8")
    print(f"{target}: {len(points)} points, {len(out['skipped'])} skipped")


if __name__ == "__main__":
    main()
