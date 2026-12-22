"""Tests of analyze_msd.py on synthetic MSDs with known β and D (no trajectory needed).

ucmd-analysis/.venv/bin/python -m pytest studies/2026-12-16_gruber-vc-nvt-Tm20-long
"""

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))
import analyze_msd as a

DT = 10.0  # ps, the run's frame interval
LAGS = np.arange(9951) * DT  # 99.5 ns


def test_lag_grid_is_log_spaced_and_in_range():
    idx = a.lag_grid(len(LAGS))
    assert idx[0] == 1 and idx[-1] <= len(LAGS) - 1
    assert np.all(np.diff(idx) > 0)
    ratios = idx[1:] / idx[:-1]
    assert ratios[-10:].max() == pytest.approx(10 ** (1 / a.POINTS_PER_DECADE), rel=0.01)


def test_diffusive_msd_passes_and_recovers_d():
    d_nm2_per_ps = 2.0e-5  # 2e-11 m²/s
    msd = {"Li": 6 * d_nm2_per_ps * LAGS, "PF6": 6 * 1.5 * d_nm2_per_ps * LAGS}
    r = a.evaluate(LAGS, msd, {"Li": 100, "PF6": 100}, {"Li": 1.0, "PF6": -1.0}, 140.0, a.T0_K)
    assert r["verdict"] == "values"
    lo, hi = r["window_ps"]
    assert hi <= a.MAX_LAG_PS and hi / lo >= a.FACTOR
    assert r["D_m2_per_s"]["Li"] == pytest.approx(2.0e-11, rel=1e-9)
    assert r["D_m2_per_s"]["PF6"] == pytest.approx(3.0e-11, rel=1e-9)
    assert all(b == pytest.approx(1.0, abs=1e-6) for _, _, b in r["beta_factor3"]["Li"])


def test_subdiffusive_ion_gives_upper_limit_from_last_window():
    msd = {"Li": 0.01 * LAGS**0.8, "PF6": 6e-5 * LAGS}
    r = a.evaluate(LAGS, msd, {"Li": 100, "PF6": 100}, {"Li": 1.0, "PF6": -1.0}, 140.0, a.T0_K)
    assert r["verdict"] == "upper limits"
    assert r["window_ps"] == [a.MAX_LAG_PS / a.FACTOR, a.MAX_LAG_PS]
    assert r["passing_windows_ps"] == []
    # the slope of t^0.8 over [10, 30] ns is below the slope over any earlier factor-3 window
    early = a.d_in_window(LAGS, msd["Li"], (1000.0, 3000.0))
    assert r["D_m2_per_s"]["Li"] < early


def test_crossover_window_starts_where_beta_reaches_the_limit():
    # β = 0.6 below 2 ns, 1 above (continuous MSD): the passing window must start at or after 2 ns
    tc = 2000.0
    msd = np.where(LAGS < tc, (LAGS / tc) ** 0.6, LAGS / tc)
    r = a.evaluate(LAGS, {"Li": msd, "PF6": msd}, {"Li": 1, "PF6": 1}, {"Li": 1.0, "PF6": -1.0}, 140.0, a.T0_K)
    assert r["verdict"] == "values"
    assert r["window_ps"][0] >= tc and r["window_ps"][1] <= a.MAX_LAG_PS


def test_windows_needs_both_series_and_factor_three():
    t = np.array([100.0, 200.0, 400.0, 800.0, 1600.0])
    ok = np.ones(5)
    assert a.windows(t, {"x": ok, "y": ok}) == [(100.0, 1600.0)]
    assert a.windows(t, {"x": ok, "y": np.array([1, 1, 0.9, 1, 1])}) == []  # 2× on each side only
    assert a.windows(t, {"x": ok}, max_lag_ps=500.0) == [(100.0, 400.0)]


def test_kappa_ne_matches_hand_formula():
    from ucmd_analysis import constants as c

    k = a.kappa_ne({"Li": 1e-11, "PF6": 2e-11}, {"Li": 10, "PF6": 10}, {"Li": 1.0, "PF6": -1.0}, 100.0, 300.0)
    hand = c.ELEMENTARY_CHARGE_C**2 * 10 * 3e-11 / (100e-27 * c.BOLTZMANN_J_PER_K * 300.0)
    assert k == pytest.approx(hand, rel=1e-12)


def test_short_run_is_refused():
    short = np.arange(1000) * DT  # 10 ns: no [10, 30] ns window
    with pytest.raises(ValueError):
        a.evaluate(short, {"Li": short, "PF6": short}, {"Li": 1, "PF6": 1}, {"Li": 1.0, "PF6": -1.0}, 1.0, 1.0)
