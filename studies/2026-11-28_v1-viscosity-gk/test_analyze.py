"""Tests of the V-1 analysis on made-up data (written before the runs). Needs numpy (ucmd-analysis venv).

    ucmd-analysis/.venv/bin/python -m pytest studies/2026-11-28_v1-viscosity-gk/test_analyze.py
"""

import importlib.util
import math
from pathlib import Path

import numpy as np
import pytest

spec = importlib.util.spec_from_file_location("v1", Path(__file__).with_name("analyze.py"))
a = importlib.util.module_from_spec(spec)
spec.loader.exec_module(a)

T_K, V_NM3 = 293.15, 78.5


def maxwell_thermo(path: Path, eta_mPa_s: float, tau_ps: float, dt_ps: float, n: int, seed: int) -> None:
    """A thermo table whose five shear components are independent Ornstein-Uhlenbeck processes with the Green-Kubo
    integral of a Maxwell fluid: eta = V/(k_B T) sigma^2 tau (diagonal built so that (xx-yy)/2 and (yy-zz)/2 are
    such processes too)."""
    rng = np.random.default_rng(seed)
    kt = a.c.BOLTZMANN_J_PER_K * T_K
    sigma_bar = math.sqrt(eta_mPa_s * 1e-3 * kt / (V_NM3 * 1e-27 * tau_ps * 1e-12)) / a.c.BAR_IN_PA
    phi = math.exp(-dt_ps / tau_ps)
    x = np.empty((5, n))
    x[:, 0] = rng.normal(size=5) * sigma_bar
    kick = rng.normal(size=(5, n)) * sigma_bar * math.sqrt(1 - phi * phi)
    for i in range(1, n):
        x[:, i] = phi * x[:, i - 1] + kick[:, i]
    xy, xz, yz, d1, d2 = x
    yy = np.zeros(n)
    xx, zz = yy + 2 * d1, yy - 2 * d2
    t = np.arange(n) * dt_ps
    cols = ["step", "time_ps", "volume_nm3", "pressure_xx_bar", "pressure_yy_bar", "pressure_zz_bar",
            "pressure_xy_bar", "pressure_xz_bar", "pressure_yz_bar"]  # fmt: skip
    data = np.column_stack([np.arange(n), t, np.full(n, V_NM3), xx, yy, zz, xy, xz, yz])
    np.savetxt(path, data, delimiter="\t", header="\t".join(cols), comments="# ")


def com_trajectory(path: Path, temperature_K: float, t_end_ps: float, seed: int, velocities: bool = True) -> None:
    """A minimal H5MD file for `com_temperature`: 40 two-atom molecules, a velocity frame every 10 ps. Both atoms of a
    molecule move together, the total momentum is zero, and every frame is scaled to a centre-of-mass temperature of
    exactly `temperature_K` (3 N_mol − 3 degrees of freedom), so the check sees T_com = temperature_K with SE 0."""
    import h5py

    rng = np.random.default_rng(seed)
    n_mol = 40
    mol = np.repeat(np.arange(n_mol), 2)
    m = np.tile([12.0, 16.0], n_mol)
    times = np.arange(0.0, t_end_ps + 1e-9, 10.0)
    frames = []
    for _ in times:
        v_mol = rng.normal(size=(n_mol, 3))
        v_mol -= v_mol.mean(axis=0)  # equal molecule masses: zero total momentum
        kin = 0.5 * 28.0 * float((v_mol**2).sum())
        v_mol *= math.sqrt(0.5 * (3 * n_mol - 3) * a.c.BOLTZMANN_KJMOL_PER_K * temperature_K / kin)
        frames.append(v_mol[mol])
    with h5py.File(path, "w") as fh:
        g = fh.create_group("particles/all")
        g["mass"] = m
        g["molecule_index"] = mol
        if velocities:
            g["velocity/time"] = times
            g["velocity/value"] = np.array(frames)


def test_the_time_decomposition_recovers_a_known_viscosity(tmp_path, monkeypatch):
    eta, tau = 3.0, 1.0
    runs = tmp_path / "runs"
    names = []
    for k in range(4):
        d = runs / f"r{k}" / "out"
        d.mkdir(parents=True)
        maxwell_thermo(d / "thermo.tsv", eta, tau, 0.01, 52_000, seed=k)
        com_trajectory(d / "trajectory.h5", T_K, 520.0, seed=k)  # since #119 a run enters only with a passed check
        names.append(f"r{k}")
    monkeypatch.setitem(a.SYSTEMS, "m1", {**a.SYSTEMS["m1"], "runs": names, "skip_ps": 20.0, "segment_ps": 100.0})
    res = a.analyse_system("m1", runs)
    print({k: res[k] for k in ("eta_mPa_s", "eta_sd_mPa_s", "t_cut_ps", "segments", "plateau_check_mPa_s")})
    assert res["segments"] == 20
    assert res["eta_mPa_s"] == pytest.approx(eta, rel=0.15)
    assert abs(res["eta_mPa_s"] - eta) < 3 * res["eta_sd_mPa_s"]
    assert 0 < res["eta_sd_mPa_s"] < 0.2 * eta
    assert res["L_nm"] == pytest.approx(V_NM3 ** (1 / 3))
    assert [r["ok"] for r in res["T_com"]] == [True] * 4 and res["excluded_runs"] == []


# ---- #119: a run that fails ADR 0020's T_com check, or has none, is left out; studies that only report it opt in


@pytest.fixture
def four_runs(tmp_path, monkeypatch):
    """Four short runs r0..r3 (two 50 ps segments each) with passing T_com checks; a fast bootstrap. Returns the runs
    folder; a test spoils a run's trajectory to make its check fail or vanish."""
    runs = tmp_path / "runs"
    names = [f"r{k}" for k in range(4)]
    for k, name in enumerate(names):
        d = runs / name / "out"
        d.mkdir(parents=True)
        maxwell_thermo(d / "thermo.tsv", 3.0, 1.0, 0.01, 12_000, seed=10 + k)
        com_trajectory(d / "trajectory.h5", T_K, 120.0, seed=10 + k)
    monkeypatch.setitem(a.SYSTEMS, "m1", {**a.SYSTEMS["m1"], "runs": names, "skip_ps": 20.0, "segment_ps": 50.0})
    tdm = a.tdm
    monkeypatch.setattr(a, "tdm", lambda curves, lags: tdm(curves, lags, n_boot=5))
    return runs


def only(runs_dir: Path, names: list[str], monkeypatch) -> dict:
    """The analysis of the named runs alone."""
    monkeypatch.setitem(a.SYSTEMS, "m1", {**a.SYSTEMS["m1"], "runs": names})
    return a.analyse_system("m1", runs_dir)


def test_a_run_that_fails_the_t_com_check_is_left_out(four_runs, monkeypatch, capsys):
    com_trajectory(four_runs / "r2" / "out" / "trajectory.h5", T_K + 0.6, 120.0, seed=12)  # 0.6 K > 0.5 K, SE 0
    res = a.analyse_system("m1", four_runs)
    assert res["segments"] == 6 and res["runs"] == 3
    assert res["runs_used"] == ["r0", "r1", "r3"]
    assert [r["run"] for r in res["excluded_runs"]] == ["r2"]
    assert "T_com" in res["excluded_runs"][0]["reason"]
    assert [(r["run"], r["ok"]) for r in res["T_com"]] == [("r0", True), ("r1", True), ("r2", False), ("r3", True)]
    assert res["T_com"][2]["T_com_K"] == pytest.approx(T_K + 0.6)
    assert "left out" in res["t_com_rule"]
    assert "r2" in capsys.readouterr().err  # said where a queue log shows it, not only in the JSON
    # the left-out run's segments do not enter: the same numbers as the three good runs alone
    ref = only(four_runs, ["r0", "r1", "r3"], monkeypatch)
    assert res["eta_mPa_s"] == ref["eta_mPa_s"] and res["eta_sd_mPa_s"] == ref["eta_sd_mPa_s"]


def test_a_missing_t_com_check_does_not_count_as_passed(four_runs):
    (four_runs / "r1" / "out" / "trajectory.h5").unlink()  # as in the rescued copies, which hold only thermo.tsv
    com_trajectory(four_runs / "r3" / "out" / "trajectory.h5", T_K, 120.0, seed=13, velocities=False)
    res = a.analyse_system("m1", four_runs)
    assert res["runs_used"] == ["r0", "r2"] and res["segments"] == 4
    assert [r["run"] for r in res["excluded_runs"]] == ["r1", "r3"]
    assert all("not checked" in r["reason"] for r in res["excluded_runs"])
    checks = {r["run"]: r for r in res["T_com"]}
    assert checks["r1"]["ok"] is False and checks["r1"]["T_com_K"] is None
    assert checks["r3"]["ok"] is False and checks["r3"]["T_com_K"] is None


def test_too_few_segments_after_leaving_runs_out_gives_no_value_and_says_why(four_runs):
    for name in ("r1", "r2", "r3"):
        (four_runs / name / "out" / "trajectory.h5").unlink()
    res = a.analyse_system("m1", four_runs)
    assert "eta_mPa_s" not in res and "fewer than three segments" in res["missing"]
    assert [r["run"] for r in res["excluded_runs"]] == ["r1", "r2", "r3"]
    assert len(res["T_com"]) == 4


def test_studies_that_only_report_the_check_opt_in_explicitly(four_runs):
    com_trajectory(four_runs / "r2" / "out" / "trajectory.h5", T_K + 0.6, 120.0, seed=12)
    (four_runs / "r3" / "out" / "trajectory.h5").unlink()
    res = a.analyse_system("m1", four_runs, t_com_report_only=True)
    assert res["segments"] == 8 and res["runs_used"] == ["r0", "r1", "r2", "r3"]
    assert res["excluded_runs"] == []
    assert [r["ok"] for r in res["T_com"]] == [True, True, False, False]
    assert "report only" in res["t_com_rule"]


def test_the_fit_recovers_two_exponentials_exactly():
    t = np.geomspace(0.5, 200, 300)
    y = 1.0 * (1 - np.exp(-t / 0.8)) + 2.0 * (1 - np.exp(-t / 40.0))
    fit = a.fit_double_exp(t, y, np.ones_like(t))
    assert fit["eta"] == pytest.approx(3.0, rel=0.02)


def test_jo_numbers():
    # feedback section 1: Delta D = 1.42e-13 m2/s / eta[Pa s] at L = 4.28 nm, 293.15 K
    assert a.yeh_hummer_dd(1e3, 4.28, 293.15) == pytest.approx(1.42e-13, rel=0.005)
    # T2 M1 kappa_NE 0.50 -> 0.65 S/m at eta = 7 mPa s (c = 0.994 mol/L)
    n = 0.994 * 1e3 * a.c.AVOGADRO_PER_MOL
    dd = a.yeh_hummer_dd(7.0, 4.28, 293.15)
    assert 0.50 + a.kappa_ne(n, dd, dd, 293.15) == pytest.approx(0.65, abs=0.006)


def test_the_t4_rule():
    assert a.verdict(1.0, 5.0).startswith("rule 1")
    assert a.verdict(0.7, 3.2).startswith("rule 2")
    assert a.verdict(0.7, 4.5).startswith("rule 3")
    assert a.verdict(1.0, 3.0).startswith("outside")
    # the margin is 25 % of the reference
    assert a.verdict(0.65 * 1.24, 3.05 * 1.24).startswith("rule 2")
    assert a.verdict(0.65 * 1.26, 3.05 * 1.26).startswith("rule 1")
