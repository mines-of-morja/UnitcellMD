"""Known answers for the Step 0 criteria of step0.py (README §4).

    ../../ucmd-analysis/.venv/bin/python -m pytest test_step0.py
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
import step0

T0 = 298.15


def series(rng, n, t_on, t_com, dt_half, half_tc, noise=1.0):
    return {"T_on_K": t_on + rng.normal(0, noise, n), "T_com_K": t_com + rng.normal(0, noise, n),
            "dT_half_K": dt_half + rng.normal(0, 0.05, n), "dT_half_raw_K": dt_half + 2 * half_tc + np.zeros(n),
            "half_T_c_K": half_tc + rng.normal(0, 0.05, n), "time_ps": np.arange(n, dtype=float), "n_dof": 12645}  # fmt: skip


def test_step0_passes_when_baoab_behaves_as_adr_0020_expects():
    rng = np.random.default_rng(1)
    gpu = series(rng, 900, T0 - 6.0, T0, 6.0, 17.0, noise=3.0)
    cpu = series(rng, 200, T0 - 6.0, T0, 6.0, 17.0, noise=3.0)
    out = step0.criteria(gpu, cpu)
    assert out["passed"] is True, out
    assert set(out["criteria"]) == {"1_T_com", "2_on_step", "3_cpu_T_on", "3_cpu_T_com"}


def test_each_criterion_can_fail_alone():
    rng = np.random.default_rng(2)
    good = series(rng, 900, T0 - 6.0, T0, 6.0, 17.0, noise=3.0)
    cpu = series(rng, 200, T0 - 6.0, T0, 6.0, 17.0, noise=3.0)
    warm = {**good, "T_com_K": good["T_com_K"] + 1.5}  # slow modes 1.5 K off: criterion 1
    assert step0.criteria(warm, {**cpu, "T_com_K": cpu["T_com_K"] + 1.5})["criteria"]["1_T_com"]["pass"] is False
    low = {**good, "T_on_K": good["T_on_K"] - 1.0}  # on-step 1 K below T0 - dT_half: criterion 2
    assert step0.criteria(low, {**cpu, "T_on_K": cpu["T_on_K"] - 1.0})["criteria"]["2_on_step"]["pass"] is False
    hot_cpu = {**cpu, "T_on_K": cpu["T_on_K"] + 5.0}  # the CPU engine disagrees: criterion 3
    out = step0.criteria(good, hot_cpu)
    assert out["criteria"]["3_cpu_T_on"]["pass"] is False and out["passed"] is False


def test_t_com_uses_adr_0020s_half_kelvin_floor():
    rng = np.random.default_rng(3)
    gpu = series(rng, 900, T0 - 6.0, T0 + 0.45, 6.0, 17.0, noise=0.2)  # SE tiny, 0.45 K off: inside 0.5 K
    cpu = series(rng, 200, T0 - 6.0, T0 + 0.45, 6.0, 17.0, noise=0.2)
    assert step0.criteria(gpu, cpu)["criteria"]["1_T_com"]["pass"] is True


def test_nhc_reading_against_the_hypothesis():
    rng = np.random.default_rng(4)
    # the hypothesis: a Nose-Hoover chain that reads K before RATTLE holds T_on at T0 - T_c/2
    nhc = series(rng, 180, T0 - 17.0, T0 - 12.0, 6.0, 17.0, noise=3.0)
    out = step0.nhc_reading(nhc)
    assert out["reading"] == "consistent with the hypothesis"
    assert abs(out["predicted_T_on_K"] - (T0 - 17.0)) < 0.1
    assert out["cancelled_run"]["deficit_K"] == round(T0 - 280.6, 2)
    fixed = series(rng, 180, T0, T0 + 4.0, 6.0, 17.0, noise=3.0)  # an engine that thermostats after RATTLE
    assert step0.nhc_reading(fixed)["reading"] == "not consistent with the hypothesis"


def test_stats_take_the_timestep_from_the_run(tmp_path, monkeypatch):
    seen = []
    monkeypatch.setattr(step0, "HERE", tmp_path)
    monkeypatch.setattr(step0.rigid, "trajectory_stats", lambda path, dt_ps, skip_ps: seen.append((dt_ps, skip_ps)))
    for name, dt_fs in (("step0", 2.0), ("step0_cpu", 1.0)):
        (tmp_path / "runs" / name).mkdir(parents=True)
        (tmp_path / "runs" / name / "run.toml").write_text(f"[run]\ntimestep_fs = {dt_fs}\nsteps = 10\n")
        step0.stats(name, 2.0)
    assert seen == [(0.002, 2.0), (0.001, 2.0)]
