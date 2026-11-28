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


def test_the_time_decomposition_recovers_a_known_viscosity(tmp_path, monkeypatch):
    eta, tau = 3.0, 1.0
    runs = tmp_path / "runs"
    names = []
    for k in range(4):
        d = runs / f"r{k}" / "out"
        d.mkdir(parents=True)
        maxwell_thermo(d / "thermo.tsv", eta, tau, 0.01, 52_000, seed=k)
        names.append(f"r{k}")
    monkeypatch.setitem(a.SYSTEMS, "m1", {**a.SYSTEMS["m1"], "runs": names, "skip_ps": 20.0, "segment_ps": 100.0})
    res = a.analyse_system("m1", runs)
    print({k: res[k] for k in ("eta_mPa_s", "eta_sd_mPa_s", "t_cut_ps", "segments", "plateau_check_mPa_s")})
    assert res["segments"] == 20
    assert res["eta_mPa_s"] == pytest.approx(eta, rel=0.15)
    assert abs(res["eta_mPa_s"] - eta) < 3 * res["eta_sd_mPa_s"]
    assert 0 < res["eta_sd_mPa_s"] < 0.2 * eta
    assert res["L_nm"] == pytest.approx(V_NM3 ** (1 / 3))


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
