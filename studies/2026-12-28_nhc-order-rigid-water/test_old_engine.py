"""Tests of old_engine.py: the same run as step0_nhc, only the old build, and the two readings.

    ucmd-analysis/.venv/bin/python -m pytest studies/2026-12-28_nhc-order-rigid-water        (from the UnitcellMD root)
"""

import importlib.util
import tomllib
from pathlib import Path

import numpy as np
import pytest

spec = importlib.util.spec_from_file_location("old_engine", Path(__file__).with_name("old_engine.py"))
old_engine = importlib.util.module_from_spec(spec)
spec.loader.exec_module(old_engine)
control, step0 = old_engine.load("control"), old_engine.load("step0")
T0 = step0.T0_K


def test_the_run_is_step0_nhc_but_for_its_title():
    theirs = tomllib.loads(control.stage_inputs()["step0_nhc"][0])
    text = old_engine.run_text(control, theirs["system"])
    ours = tomllib.loads(text)
    assert ours.pop("title") != theirs.pop("title")
    assert ours == theirs
    assert text.splitlines()[0].startswith("# 2026-12-28_nhc-order-rigid-water") and "approved" not in text


def test_only_a_clean_build_of_the_old_commit_runs():
    def check(version):
        old_engine.require_old(version, control.build_commit(version))

    check("ucmd 0.0.0 (6d00bc2a1b2c)")
    for other in ("ucmd 0.0.0 (b2611e2bf854)", "ucmd 0.0.0 (6d00bc2a1b2c-dirty)", "ucmd 0.0.0 (unknown)", ""):
        with pytest.raises(SystemExit, match="6d00bc2"):
            check(other)


def frames(rng, t_on, half_t_c, n=180):
    return {"T_on_K": t_on + rng.normal(0, 1.0, n), "T_com_K": t_on + rng.normal(0, 3.0, n),
            "half_T_c_K": half_t_c + rng.normal(0, 0.1, n)}  # fmt: skip


@pytest.mark.parametrize(
    ("t_on", "half_t_c", "order", "size"),
    [
        (T0 - 17.5, 17.5, "yes", "yes"),  # the order explains both
        (T0 - 10.0, 10.0, "yes", "no"),  # the mechanism holds, but the cancelled run lost 7.5 K more
        (T0 - 17.5, 10.0, "no", "yes"),  # as cold as the cancelled run, for another reason
        (T0, 17.5, "no", "no"),  # the old engine is not cold at all
    ],
)
def test_the_two_questions_are_answered_apart(t_on, half_t_c, order, size):
    rng = np.random.default_rng(7)
    out = old_engine.reading(frames(rng, t_on, half_t_c), frames(rng, T0, half_t_c), step0)
    assert out["1_order_explains_this_run"]["answer"] == order
    assert out["2_size_of_the_cancelled_run"]["answer"] == size
    assert abs(out["fixed"]["deficit_K"]) < 0.5


def test_the_fixed_arm_may_be_missing():
    out = old_engine.reading(frames(np.random.default_rng(8), T0 - 17.5, 17.5), None, step0)
    assert "fixed" not in out


def test_allowance():
    assert old_engine.allowance(17.55, 0.2) == pytest.approx(1.755)
    assert old_engine.allowance(1.0, 0.1) == 0.5
    assert old_engine.allowance(1.0, 0.6) == 1.2


def test_the_trial_is_the_same_run_but_shorter():
    path = Path(__file__).with_name("trial") / "trial.py"
    trial_spec = importlib.util.spec_from_file_location("trial", path)
    trial = importlib.util.module_from_spec(trial_spec)
    trial_spec.loader.exec_module(trial)
    long, short = tomllib.loads(old_engine.run_text(control, "x")), tomllib.loads(trial.nhc_text())
    assert (long["run"].pop("steps"), short["run"].pop("steps")) == (10000, 3000)
    assert long["output"].pop("checkpoint") != short["output"].pop("checkpoint")
    assert (long.pop("system"), short.pop("system")) == ("x", "../start.ucsys")
    assert long == short
    assert "barostat" not in tomllib.loads(trial.equilibration_text())
