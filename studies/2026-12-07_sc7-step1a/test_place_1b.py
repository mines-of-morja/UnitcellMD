"""Tests of the step-1b placement rule (README "Step 1b placement").

python3 -m pytest studies/2026-12-07_sc7-step1a/test_place_1b.py
"""

from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import place_1b as p


def doc(lin, quad):
    return {"s_eps_at_dh_target": {"linear": lin, "quadratic": quad}}


def test_go_at_the_linear_crossing_rounded():
    d = p.place(doc(0.73214, 0.7351))
    assert d["go"] and d["s_eps"] == 0.732 and d["s_sigma"] == 0.98


def test_stop_outside_the_map():
    d = p.place(doc(None, None))
    assert not d["go"]
    assert "not reached" in d["reason"]


def test_stop_when_visibly_nonlinear():
    d = p.place(doc(0.72, 0.75))
    assert not d["go"] and "non-linear" in d["reason"]


def test_quadratic_missing_is_not_a_stop():
    assert p.place(doc(0.75, None))["go"]


def test_limit_is_inclusive_of_small_differences():
    assert p.place(doc(0.75, 0.75 + p.NONLINEAR_LIMIT - 1e-6))["go"]
