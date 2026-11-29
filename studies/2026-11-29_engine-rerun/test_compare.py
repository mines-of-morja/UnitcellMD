"""Tests of the statistics in compare.py."""

from __future__ import annotations

import math
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))
import compare as c


def test_blocks_of_constant_series():
    m, s = c.blocks([2.0] * 100)
    assert m == 2.0 and s == 0.0


def test_blocks_standard_error():
    values = [float(k // 20) for k in range(100)]  # five blocks with means 0..4
    m, s = c.blocks(values)
    assert m == pytest.approx(2.0)
    assert s == pytest.approx(math.sqrt(2.5) / math.sqrt(5))


def test_one_against_one_limit():
    r = c.one_against_one((1.0, 0.3), (2.0, 0.4))
    assert r["limit"] == pytest.approx(2.776 * 0.5)
    assert r["agrees"] and not r["twice_limit"]
    r = c.one_against_one((1.0, 0.03), (2.0, 0.04))
    assert not r["agrees"] and r["twice_limit"]


def test_three_against_three_pools_the_variance():
    r = c.three_against_three([1.0, 2.0, 3.0], [2.0, 3.0, 4.0])
    assert r["difference"] == pytest.approx(1.0)
    assert r["limit"] == pytest.approx(2.776 * math.sqrt(2 * 1.0 / 3))
    assert r["agrees"]
