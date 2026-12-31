"""The rule of ADR 0020 as evaluate.py applies it, and the run.toml that run.sh makes."""

import json
import tomllib
from pathlib import Path

import pytest
from evaluate import HERE, SEEDS, T0, mean, reading

FIRST = json.loads((HERE / "first_check_tcom.json").read_text())


def run(dev: float, se: float = 0.32) -> dict:
    return {"T_com_K": T0 + dev, "T_com_stderr_K": se, "T_onstep_K": 250.13}


def test_first_check_fails_by_the_rule():
    first = reading([run(0.0)] * 3, FIRST)["first_check"]
    assert not first["pass"]
    assert first["allowed_K"] == pytest.approx(0.648, abs=1e-3)
    assert first["pass"] == FIRST["pass"]


def test_mean_and_its_two_errors():
    m, blocks, scatter = mean([run(-0.3, 0.3), run(0.0, 0.3), run(0.3, 0.3)])
    assert m == pytest.approx(T0)
    assert blocks == pytest.approx(0.3 / 3**0.5)
    assert scatter == pytest.approx(0.3 / 3**0.5)


@pytest.mark.parametrize(
    ("devs", "outcome"),
    [((-0.4, 0.1, 0.2), "A"), ((-0.4, -0.5, -0.5), "A"), ((-0.9, -0.5, -0.6), "B"), ((0.9, 0.5, 0.6), "C")],
)
def test_outcomes(devs, outcome):
    assert reading([run(x) for x in devs], FIRST)["outcome"].startswith(outcome)


def test_first_check_never_enters_the_verdict():
    new = [run(-0.4), run(-0.4), run(-0.4)]
    a, b = reading(new, FIRST), reading(new, FIRST | {"T_com_K": 200.0})
    assert a["verdict_three_new"] == b["verdict_three_new"] and a["outcome"] == b["outcome"]
    assert a["all_four_reported_only"] != b["all_four_reported_only"]


def test_new_seeds_and_the_first_checks_run_toml():
    text = (HERE / "run_first_check.toml").read_text()
    first = tomllib.loads(text)
    assert text.count("seed = 20261318\n") == 1
    assert first["run"]["seed"] not in SEEDS and len(set(SEEDS)) == 3
    assert first["thermostat"]["temperature_K"] == FIRST["T_set_K"] == first["velocities"]["temperature_K"]
    assert first["output"]["trajectory"]["velocities"] is True
    script = (Path(HERE) / "run.sh").read_text()
    assert all(str(s) in script for s in SEEDS)
