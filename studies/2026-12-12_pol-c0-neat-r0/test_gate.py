"""Tests of the C0 gates: the decision rules of README §5 and the health checks of §4."""

import importlib.util
from pathlib import Path

import numpy as np
import pytest

spec = importlib.util.spec_from_file_location("c0_gate", Path(__file__).with_name("gate.py"))
gate = importlib.util.module_from_spec(spec)
spec.loader.exec_module(gate)


@pytest.mark.parametrize(
    ("value", "se", "expected"),
    [
        (1.0, 0.01, "pass"),
        (1.19, 0.01, "pass"),  # inside the interval, near its edge
        (1.23, 0.01, "fail"),  # outside by 3 SE
        (0.77, 0.01, "fail"),
        (1.21, 0.01, "inconclusive"),  # outside by 1 SE
        (1.0, 0.06, "inconclusive"),  # SE above a quarter of the tolerance
        (float("nan"), 0.01, "inconclusive"),
    ],
)
def test_verdict(value, se, expected):
    assert gate.verdict(value, se, 1.0, 0.2) == expected


def test_intervals_are_those_of_the_readme():
    lo_hi = {k: (round((r - t) * 1e9, 3), round((r + t) * 1e9, 3)) for k, (r, t) in gate.D.items()}
    assert lo_hi == {"emc_200": (0.732, 1.098), "dmc_200": (1.258, 1.888)}
    assert [round(r + t, 4) for r, t in gate.RHO.values()] == [1.0336, 1.0740]


def test_overall_needs_every_pass_and_healthy_runs():
    assert gate.overall(["pass", "pass"], True) == "pass"
    assert gate.overall(["pass", "pass"], False) == "inconclusive"
    assert gate.overall(["pass", "inconclusive"], True) == "inconclusive"
    assert gate.overall(["fail", "pass"], True) == "fail"
    assert gate.overall([], True) == "inconclusive"


def thermo(n=1001, **over):
    t = np.linspace(0, 10000, n)
    th = {"step": t * 1000, "time_ps": t, "temperature_K": np.full(n, 298.15), "volume_nm3": np.full(n, 30.0),
          "drude_temperature_K": np.full(n, 1.0), "drude_max_distance_nm": np.full(n, 0.01)}  # fmt: skip
    th.update({k: np.full(n, v) for k, v in over.items()})
    return th


def test_health():
    last = 10_000_000
    assert gate.health(thermo(), last) == []
    assert gate.health(thermo(temperature_K=310.0), last)
    assert gate.health(thermo(drude_temperature_K=3.0), last)
    assert gate.health(thermo(drude_max_distance_nm=0.03), last)
    assert gate.health(thermo(temperature_K=float("nan")), last)
    assert gate.health(thermo(), last + 1000)  # stopped early


def test_density_uses_only_the_second_5_ns():
    th = thermo()
    th["volume_nm3"][th["time_ps"] <= 5000] = 99.0
    rho, se = gate.density(th, 1000.0)
    assert rho == pytest.approx(1000.0 * 1.66053906660e-24 / 30.0e-21)
    assert se == pytest.approx(0.0, abs=1e-12)
