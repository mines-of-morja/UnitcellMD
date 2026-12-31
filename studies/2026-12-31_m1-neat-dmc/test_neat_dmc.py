"""Tests on synthetic data: known D and viscosity come back, the readings follow the README, the inputs are the control's."""

import importlib.util
import math
import tomllib
from pathlib import Path

import numpy as np
import pytest

HERE = Path(__file__).resolve().parent
h5py = pytest.importorskip("h5py")
pytest.importorskip("ucmd_analysis")


def load(name):
    spec = importlib.util.spec_from_file_location(f"neat_dmc_{name}", HERE / f"{name}.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


analyze, pipeline = load("analyze"), load("pipeline")
PLAN = tomllib.loads((HERE / "plan.toml").read_text())


def test_green_kubo_gives_back_a_known_viscosity(tmp_path):
    """Six runs of 600 ps whose stress decays with one time: eta = V/(kT) <P^2> tau."""
    rng = np.random.default_rng(1)
    c = analyze.v1.c
    t0, v, tau, dt, eta = 298.15, 69.0, 2.0, 0.02, 1.4
    var = eta * 1e-3 * c.BOLTZMANN_J_PER_K * t0 / (v * 1e-27) / (tau * 1e-12) / 1e10  # bar^2
    a, n = math.exp(-dt / tau), 30000
    v1 = analyze.v1
    curves = []
    for _ in range(6):
        noise = rng.normal(size=(5, n)) * math.sqrt(var * (1 - a * a))
        x = np.empty((5, n))
        x[:, 0] = rng.normal(size=5) * math.sqrt(var)
        for i in range(1, n):
            x[:, i] = a * x[:, i - 1] + noise[:, i]
        d, parts = v1.segments(np.arange(n) * dt, x, 50.0, 125.0)
        n_lag = int(v1.T_MAX_FRACTION * 125.0 / d) + 1
        curves += [v1.running_eta(p, d, v, t0, n_lag) for p in parts]
    res = v1.tdm(np.array(curves), np.arange(n_lag) * dt, n_boot=30)
    assert len(curves) == 24
    assert res["eta_mPa_s"] == pytest.approx(eta, abs=4 * res["eta_sd_mPa_s"])
    assert res["eta_sd_mPa_s"] / eta < 0.12


def walk(path, d_nm2_ps, t0, seed, hot=1.0):
    """A trajectory of 200 one-atom molecules that diffuse with a known D and have velocities at t0 * hot."""
    from ucmd_analysis import constants as c

    rng = np.random.default_rng(seed)
    n, frames, dt, mass = 200, 1501, 2.0, 90.08
    steps = rng.normal(size=(frames, n, 3)) * math.sqrt(2 * d_nm2_ps * dt)
    steps[0] = rng.uniform(0, 3, size=(n, 3))
    kt = c.BOLTZMANN_KJMOL_PER_K * t0 * hot
    vel = rng.normal(size=(frames, n, 3)) * math.sqrt(kt / mass)
    vel -= vel.mean(axis=1, keepdims=True)  # the runs remove the total momentum
    time = np.arange(frames) * dt
    return np.cumsum(steps, axis=0), vel, time, np.full(n, mass)


def test_diffusion_and_temperature_check(tmp_path, monkeypatch):
    """diffusion_run on stand-ins for the readers: D within 5 %, and a run 5 K too warm is refused."""
    from ucmd_analysis.transport import FitWindow, slope

    x, vel, time, mass = walk(tmp_path, 0.75e-3, 298.15, 3)
    com = x - x.mean(axis=1, keepdims=True)
    lags = np.arange(250)
    msd = np.array([np.mean(np.sum((com[k:] - com[: len(com) - k]) ** 2, axis=2)) for k in lags])
    assert slope(lags * 2.0, msd, FitWindow()) / 6 == pytest.approx(0.75e-3, rel=0.05)
    for hot, ok in ((1.0, True), (1 + 5 / 298.15, False)):
        _, vel, time, mass = walk(tmp_path, 0.75e-3, 298.15, 4, hot)
        with h5py.File(tmp_path / f"{ok}.h5", "w") as fh:
            g = fh.create_group("particles/all")
            g["velocity/time"], g["velocity/value"] = time, vel
            g["mass"], g["molecule_index"] = mass, np.arange(len(mass))
        assert analyze.v1.t_com_check(tmp_path / f"{ok}.h5", 298.15, 500.0)["ok"] is ok


def result(d=0.75, eta=1.37, complete=True, bound=False):
    return {
        "complete": complete,
        "D_YH_1e-9_m2_s": [d, 0.015],
        "viscosity": {"eta_mPa_s": eta, "eta_sd_mPa_s": 0.08, "lower_bound": bound},
    }


@pytest.mark.parametrize(
    ("kw", "verdict"),
    [
        ({}, "A"),
        ({"d": 0.84}, "A"),
        ({"d": 0.90}, "B"),
        ({"d": 0.60}, "B"),
        ({"eta": 2.4}, "C"),
        ({"complete": False}, "none"),
        ({"bound": True}, "none"),
    ],
)
def test_readings(kw, verdict):
    assert analyze.reading(result(**kw), None)["verdict"].startswith(verdict)


def test_heat_of_vaporization_is_read_from_step_2():
    step2 = {"species": {"dmc": {"models": {"m1": {"dh_vap_md_kJ_mol": [51.0, 0.1], "rho_g_cm3": [1.087, 0.001]}}}}}
    out = analyze.reading(result(), step2)
    assert out["dHvap"]["within_1_kJ_mol"] and out["verdict"].startswith("A")


def test_inputs_are_the_controls(tmp_path, monkeypatch):
    monkeypatch.setenv("NEAT_DMC_DATA", str(tmp_path))
    arm = pipeline.Arm(HERE / "plan.toml", "m1")
    arm.t_set = lambda: 294.2
    seeds = set()
    for stage, part in (("dthalf", ""), ("nvt", ""), ("gk", "a"), ("gk", "b")):
        for r in (1, 2, 3) if stage != "dthalf" else (1,):
            text, steps = arm.toml(stage, arm.package("nvt"), r, part)
            doc = tomllib.loads(text)
            seeds.add(doc["run"]["seed"])
            assert doc["run"]["timestep_fs"] == 1.0 and doc["run"]["steps"] == steps
            (ff,) = doc["providers"]
            assert (ff["cutoff_nm"], ff["ewald_tolerance"], ff["dispersion_correction"]) == (1.4, 1e-5, True)
            if stage == "gk":
                assert doc["output"]["thermo"]["every"] == 3 and doc["output"]["thermo"]["pressure_tensor"]
                assert doc["thermostat"]["tau_ps"] == 1.0
            if stage != "dthalf":
                assert doc["output"]["trajectory"]["velocities"]
                assert doc["thermostat"]["temperature_K"] == 294.2
    assert len(seeds) == 10
    assert max(PLAN["protocol"]["gk_starts_ps"].values()) <= PLAN["protocol"]["nvt_steps"] * 1e-3
