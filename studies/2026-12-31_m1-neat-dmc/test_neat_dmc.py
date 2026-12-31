"""Tests on synthetic data: known D and viscosity come back, the readings follow the README, the inputs are the control's."""

import hashlib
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
BLOBS = {
    "centres.py": "d29511ef8ce3cdf748936fd654c2d33beb6c81df",
    "transverse.py": "bd91495501fcd68e082c1946c0c1518fa8e99925",
}
PLAN = tomllib.loads((HERE / "plan.toml").read_text())


def test_copied_code_is_the_committed_one():
    """Blob ids of claude/velcheck-transport at 8457f82."""
    for name, blob in BLOBS.items():
        raw = (HERE / "from_transport" / name).read_bytes()
        assert hashlib.sha1(b"blob %d\0" % len(raw) + raw).hexdigest() == blob, name


def test_motion_gives_back_a_known_viscosity(tmp_path):
    """Independent random walkers do not share momentum: S(k) = N m^2 D, so eta(k) = kT rho/(k^2 m D) for every k."""
    kt = 1.380649e-23 * 298.15
    n, frames, box, mass, d = 400, 4001, 4.09, 90.08, 0.6e-3  # nm2/ps
    for r in (1, 2, 3):
        rng = np.random.default_rng(r)
        x = np.cumsum(rng.normal(size=(frames, n, 3)) * math.sqrt(2 * d), axis=0) + rng.uniform(0, box, (1, n, 3))
        run = tmp_path / "runs/nvt" / f"s{r}"
        run.mkdir(parents=True)
        edge = np.full(3, box)
        np.savez(run / "c.npz", r=x, box=edge, box_last=edge, t=np.arange(frames) * 1.0, mass=np.full(n, mass))
        analyze.tool("transverse.py", "displace", run / "c.npz", run / "transverse.npz")
    p = {**PLAN["protocol"], "nvt_skip_ps": 0.0}
    out = analyze.viscosity(tmp_path, ["s1", "s2", "s3"], p)
    rho, m = n * mass * 1.66053906892e-27 / (box * 1e-9) ** 3, mass * 1.66053906892e-27
    k2 = (2 * math.pi / (box * 1e-9)) ** 2
    known = kt * rho / (k2 * m * d * 1e-6) * 1e3
    value, se = out["smallest_k"]
    assert abs(value / known - 1) < 4 * se / value and se / value < 0.12
    assert set(out) >= {"eta_mPa_s", "eta_sd_mPa_s", "lower_bound", "yeh_hummer_dD_m2_s"}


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
    for stage, r in (("dthalf", 1), ("nvt", 1), ("nvt", 2), ("nvt", 3)):
        text, steps = arm.toml(stage, r)
        doc = tomllib.loads(text)
        seeds.add(doc["run"]["seed"])
        assert doc["run"]["timestep_fs"] == 1.0 and doc["run"]["steps"] == steps
        (ff,) = doc["providers"]
        assert (ff["cutoff_nm"], ff["ewald_tolerance"], ff["dispersion_correction"]) == (1.4, 1e-5, True)
        assert "pressure_tensor" not in doc["output"]["thermo"]
        if stage == "nvt":
            assert steps == 5_000_000 and doc["output"]["trajectory"]["every"] == 1000
            assert doc["output"]["trajectory"]["velocities"] and doc["thermostat"]["temperature_K"] == 294.2
    assert len(seeds) == 4
