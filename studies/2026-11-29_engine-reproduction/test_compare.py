"""Tests of compare.py on synthetic thermo rows."""

from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import compare as c


def rows(n: int = c.ROWS, change: tuple[int, str, str] | None = None) -> list[dict[str, str]]:
    out = []
    for k in range(n):
        r = {col: f"{1.0 + k:.6e}" for col in c.COLUMNS}
        r["step"], r["pressure_bar"] = str(100 * k), "nan" if k % 5 else "1.0"
        out.append(r)
    if change:
        out[change[0]][change[1]] = change[2]
    return out


def test_identical():
    r = c.compare(rows(), rows())
    assert r["complete"] and r["identical"] and r["first_difference"] is None
    assert r["potential_step0_relative"] == 0.0


def test_first_difference_is_reported():
    r = c.compare(rows(), rows(change=(7, "volume_nm3", "8.000001e+00")))
    assert not r["identical"]
    assert r["first_difference"]["row"] == 7 and r["first_difference"]["column"] == "volume_nm3"
    assert r["max_relative_difference"]["volume_nm3"] > 0


def test_pressure_is_not_compared():
    a, b = rows(), rows()
    b[0]["pressure_bar"] = "999.0"
    r = c.compare(a, b)
    assert r["identical"] and r["pressure_bar_max_abs_difference"] == 998.0


def test_short_run_is_incomplete():
    assert c.compare(rows(), rows(n=50)) == {"complete": False, "rows": 50}
