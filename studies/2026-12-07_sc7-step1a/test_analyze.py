"""Tests of the step-1a analysis: analytic cases only (no run output needed).

ucmd-analysis/.venv/bin/python -m pytest studies/2026-12-07_sc7-step1a/test_analyze.py
"""

from __future__ import annotations

import math
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))

import analyze as a


def test_dh_vap_definition():
    # U_gas - U_liq/N + RT with RT at 298.15 K from the constants module (about 2.479 kJ/mol)
    rt = a.GAS_CONSTANT_KJ_PER_MOL_K * 298.15
    assert math.isclose(a.dh_vap(-10.0, -60.0, 298.15), 50.0 + rt)
    assert 2.47 < rt < 2.49


def test_block_mean_se_constant_series_has_zero_error():
    m, se = a.block_mean_se([3.0] * 100)
    assert m == 3.0 and se == 0.0


def test_block_mean_se_known_blocks():
    x = [float(i // 10) for i in range(50)]  # five blocks with means 0..4
    m, se = a.block_mean_se(x, 5)
    assert m == 2.0
    assert math.isclose(se, math.sqrt(2.5) / math.sqrt(5))


def test_linear_crossing_inside_and_outside():
    xs, ys = [1.0, 0.85, 0.70], [53.0, 47.0, 41.0]  # slope 40 per unit s_eps
    assert math.isclose(a.crossing(xs, ys, 44.0), 0.775)
    assert a.crossing(xs, ys, 35.0) is None


def test_quadratic_crossing_recovers_exact_quadratic():
    f = lambda x: 10 + 20 * x + 30 * x * x
    xs = [1.0, 0.85, 0.70]
    root = a.quadratic_crossing(xs, [f(x) for x in xs], f(0.8))
    assert root == pytest.approx(0.8, abs=1e-12)


def test_quadratic_crossing_of_linear_data_equals_linear():
    xs, ys = [1.0, 0.85, 0.70], [53.0, 47.0, 41.0]
    assert a.quadratic_crossing(xs, ys, 44.0) == pytest.approx(a.crossing(xs, ys, 44.0))


def test_density_conversion():
    # 1 mol of mass in 1/N_A of ... : 500 molecules of 104.1 amu in 85 nm^3 is about 1.017 g/cm^3
    mass_g = 500 * 104.1 * a.AMU_IN_G
    assert math.isclose(mass_g / (85.0 * a.CM3_PER_NM3), 1.0170, rel_tol=1e-3)


def test_targets_from_the_ledger_and_design():
    import json

    ledger = json.loads(a.LEDGER.read_text())["entries"][a.RHO_KEY]
    assert ledger["checked_vor"] is True
    assert ledger["value"]["rho_g_cm3"] == pytest.approx(1.00688)
    assert (a.DH_TARGET, a.DH_TOL) == (40.5, 1.0)
