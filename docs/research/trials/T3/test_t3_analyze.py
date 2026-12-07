"""The T3 decision on synthetic numbers (plain Python; any venv with numpy and pytest)."""

from __future__ import annotations

import math
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))
import t3_analyze as t3


def test_mean_se():
    m = t3.mean_se([1.0, 2.0, 3.0])
    assert m["mean"] == 2.0 and m["se"] == pytest.approx(1.0 / math.sqrt(3.0))


def test_compare_and_rule_1():
    a = {"mean": 10.0, "se": 0.3}
    b = {"mean": 10.8, "se": 0.4}  # Δ 0.8, combined SE 0.5: 1.6 sigma
    c = t3.compare(a, b)
    assert c["combined_se"] == pytest.approx(0.5) and c["sigmas"] == pytest.approx(1.6)
    assert not c["resolved"] and c["delta_rel_pct"] == pytest.approx(8.0)
    assert t3.decide({"Li": c, "EC": c})["rule"] == 1


def test_any_species_fires_rule_2():
    quiet = t3.compare({"mean": 10.0, "se": 0.3}, {"mean": 10.1, "se": 0.3})
    loud = t3.compare({"mean": 10.0, "se": 0.3}, {"mean": 11.2, "se": 0.4})  # 2.4 sigma
    d = t3.decide({"Li": quiet, "PF6": quiet, "EC": loud, "EMC": quiet})
    assert d["rule"] == 2 and d["changed"] == ["EC"]
    assert t3.compare({"mean": 10.0, "se": 0.3}, {"mean": 8.9, "se": 0.4})["resolved"]  # a drop counts too
