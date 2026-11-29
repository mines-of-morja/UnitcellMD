"""Criteria 1 and 2 of README.md: the old and the new arm against the original thermo rows.

    python3 studies/2026-11-29_engine-reproduction/compare.py      # writes result.json here

Standard library only.
"""

from __future__ import annotations

import json
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent
STUDIES = HERE.parent
ROWS = 201  # steps 0 .. 20000, every 100
COLUMNS = ("step", "time_ps", "potential_kjmol", "kinetic_kjmol", "total_kjmol",
           "conserved_energy_kjmol", "temperature_K", "volume_nm3")  # fmt: skip
ORIGIN = {
    "m1_1M": "2026-11-24_parameter-sensitivity-1M/runs/base_s1/T20C",
    "emc": "2026-11-25_timestep-emc-1fs/runs/emc_500_s1/T25C",
    "water": "2026-11-25_water-npt-gpu/runs/spcfw_512_s1/T25.01C",
}


def table(path: Path) -> tuple[list[str], list[list[str]]]:
    lines = path.read_text().splitlines()
    names = lines[0].lstrip("# ").split("\t")
    return names, [line.split("\t") for line in lines[1:] if line.strip()]


def rows_of(path: Path) -> list[dict[str, str]]:
    names, rows = table(path)
    return [dict(zip(names, r, strict=True)) for r in rows[:ROWS]]


def compare(original: list[dict[str, str]], rerun: list[dict[str, str]]) -> dict:
    """Text equality of COLUMNS row by row, plus the largest relative difference per column."""
    if len(rerun) < ROWS or len(original) < ROWS:
        return {"complete": False, "rows": min(len(rerun), len(original))}
    first, worst = None, {}
    for k, (a, b) in enumerate(zip(original, rerun, strict=True)):
        for c in COLUMNS:
            if a[c] != b[c] and first is None:
                first = {"row": k, "step": a["step"], "column": c, "original": a[c], "rerun": b[c]}
            x, y = float(a[c]), float(b[c])
            rel = abs(x - y) / abs(x) if x != 0 else abs(y)
            worst[c] = max(worst.get(c, 0.0), rel)
    p0 = float(original[0]["potential_kjmol"])
    q0 = float(rerun[0]["potential_kjmol"])
    pressure = [
        (a.get("pressure_bar", "nan"), b.get("pressure_bar", "nan")) for a, b in zip(original, rerun)
    ]
    finite = [(float(a), float(b)) for a, b in pressure if math.isfinite(float(a)) and math.isfinite(float(b))]
    return {
        "complete": True,
        "identical": first is None,
        "first_difference": first,
        "max_relative_difference": worst,
        "potential_step0_relative": abs(p0 - q0) / abs(p0),
        "pressure_bar_max_abs_difference": max((abs(a - b) for a, b in finite), default=None),
    }


def main() -> None:
    result: dict = {"rows": ROWS, "columns": list(COLUMNS), "cases": {}}
    for case, origin in ORIGIN.items():
        original = rows_of(STUDIES / origin / "out/thermo.tsv")
        result["cases"][case] = {}
        for arm in ("old", "new"):
            path = HERE / "runs" / case / arm / "out/thermo.tsv"
            result["cases"][case][arm] = compare(original, rows_of(path)) if path.is_file() else None
    c = result["cases"]
    done = all(c[k][a] and c[k][a]["complete"] for k in c for a in ("old", "new"))
    if done:
        det = all(c[k]["old"]["identical"] for k in c)
        same = all(c[k]["new"]["identical"] for k in c)
        result["criterion_1_deterministic"] = det
        result["criterion_2_unchanged"] = same
        result["reading"] = (
            "dynamics unchanged: the c2cc427 results stand" if det and same
            else "dynamics changed: full rerun of base_s1..3" if det
            else "not deterministic: text equality cannot decide; full rerun of base_s1..3"
        )
    (HERE / "result.json").write_text(json.dumps(result, indent=1) + "\n")
    print(json.dumps({k: v for k, v in result.items() if k != "cases"}, indent=1))
    for k in c:
        for a in ("old", "new"):
            r = c[k][a]
            print(k, a, "missing" if r is None else ("identical" if r.get("identical") else r))


if __name__ == "__main__":
    main()
