"""Tests of README section 10 (the L++ gap of C2) on synthetic data with known answers. Needs the ucmd-analysis venv:

    ucmd-analysis/.venv/bin/python -m pytest ../UnitcellMD-wtsc2/studies/2026-12-07_sc2-a15-gk-velocities
"""

import importlib.util
from pathlib import Path

import numpy as np
import pytest


def _load(name: str):
    spec = importlib.util.spec_from_file_location(f"sc2_{name}", Path(__file__).with_name(f"{name}.py"))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


a = _load("analyze")
syn = _load("synthetic")
WINDOW, MAX_LAG = (1.0, 2.0), 2.0  # ps: the plateau of the synthetic currents is reached by 2 ps


def short(seed: int, frames: int = 20001, **defects) -> tuple:
    """200 ps (by default) of the calibrated currents (README section 10, part D), frames every 10 fs."""
    cation, anion = syn.model(0.037)
    return syn.caged_trajectory(np.random.default_rng(seed), frames=frames, every=10, cation=cation, anion=anion,
                                **defects)  # fmt: skip


def terms(traj, n_blocks: int = 5) -> dict:
    return a.gap_terms(traj, a.T_K, "Li", "PF6", plateau_ps=WINDOW, max_lag_ps=MAX_LAG, n_blocks=n_blocks)["terms"]


def test_lsq_weights_give_the_least_squares_slope_and_the_kernel_of_a_parabola() -> None:
    rng = np.random.default_rng(1)
    n, h = 501, 0.01
    y = np.cumsum(rng.normal(size=n))
    w = a.lsq_weights(n)
    assert w.sum() == pytest.approx(1.0, rel=1e-12)
    assert w @ np.diff(y) / h == pytest.approx(np.polyfit(np.arange(n) * h, y, 1)[0], rel=1e-10)
    # a running integral I = c₂ τ² over a window of half-width b: the uniform mean is c₂ b²/3, the parabola's
    # c₂ b²/5, so the Einstein fit lies (2/15) |c₂| b² above Green–Kubo when I is concave (continuum limit; the
    # discrete value differs by O(1/n), so a fine grid)
    n = 5001
    tau = np.linspace(-2.5, 2.5, n)
    i_t = -1.0 * tau**2
    kernel = a.lsq_weights(n) @ (0.5 * (i_t[1:] + i_t[:-1])) - i_t.mean()
    assert kernel == pytest.approx(2 / 15 * 2.5**2, rel=2e-3)


def test_the_terms_add_up_and_reproduce_the_c2_values() -> None:
    traj, _ = short(2)
    t = terms(traj)
    gk = a.onsager_green_kubo(traj, a.T_K, "Li", "PF6", plateau_ps=WINDOW, max_lag_ps=MAX_LAG, n_blocks=5)
    for name in ("L_pp", "L_mm", "L_pm"):
        b = {k: np.array(v["blocks"]) for k, v in t[name].items()}
        scale = np.abs(b["einstein"]).max()
        assert np.allclose(b["kernel"] + b["edge"] + b["consistency"], b["total"], rtol=0, atol=1e-12 * scale)
        assert np.allclose(b["einstein"] - b["gk"], b["total"], rtol=0, atol=1e-12 * scale)
        assert t[name]["gk"]["mean"] == pytest.approx(gk["green_kubo"][name]["mean"], rel=1e-9)
    # the Einstein value is the least-squares slope over exactly the window's lags (both ends included)
    m = traj.system.masses
    bary = np.einsum("fad,a->fd", traj.positions_nm, m / m.sum())
    r = traj.positions_nm[:, 0, :] - bary
    size = len(traj) // 5
    lags = np.arange(size) * 0.01
    inside = (lags >= WINDOW[0] - 1e-9) & (lags <= WINDOW[1] + 1e-9)
    want = [0.5 * np.polyfit(lags[inside], a.msd_series(r[k * size : (k + 1) * size])[inside], 1)[0]
            for k in range(5)]  # fmt: skip
    assert t["L_pp"]["einstein"]["mean"] == pytest.approx(syn.l_per_integral() * np.mean(want), rel=1e-9)


def test_the_consistency_term_vanishes_when_positions_are_the_integral_of_the_velocities() -> None:
    """Positions are the trapezoid integral of the velocities on the 1 fs grid, as velocity Verlet writes them; the
    frames are 10 fs apart, so the trapezoid on the frames differs from it by the cage oscillation's quadrature
    error, which stays bounded and does not grow into a slope."""
    traj, exact = short(3)
    t = terms(traj)
    for name in ("L_pp", "L_mm"):
        assert abs(t[name]["consistency"]["mean"]) < 1e-3 * exact[name]
        assert t[name]["consistency"]["sem"] < 0.02 * t[name]["edge"]["sem"]
    g = a.gap_terms(traj, a.T_K, "Li", "PF6", plateau_ps=WINDOW, max_lag_ps=MAX_LAG, n_blocks=5)
    assert g["path_mismatch_nm"]["Li"]["max"] < 0.05  # quadrature error of the oscillation, nm
    assert g["window_lags_ps"] == pytest.approx(list(WINDOW))


def test_the_consistency_term_finds_velocities_that_are_too_small() -> None:
    """Cation velocities 5 % too small (positions untouched): the term takes 1 − 0.95² of the Einstein value, the
    part of the positions' motion the velocities do not carry (8 seeds gave 0.0973–0.0977)."""
    traj, exact = short(3, cation_velocity_scale=0.95)
    t = terms(traj)
    assert t["L_pp"]["consistency"]["mean"] / t["L_pp"]["einstein"]["mean"] == pytest.approx(1 - 0.95**2, abs=0.002)
    assert abs(t["L_mm"]["consistency"]["mean"]) < 1e-3 * exact["L_mm"]


def test_the_consistency_term_finds_motion_the_velocities_lack() -> None:
    """A random walk in the stored cation positions only, diffusion D_w per component: Einstein exceeds Green–Kubo
    by 3 D_w in units of the integral, here 30 % of L₊₊. 1 ns; the walk's own sampling scatters the estimate by
    0.05 (standard deviation over 8 seeds, mean 0.304), so the band is three of them."""
    exact_pp = short(4, frames=1001)[1]["L_pp"]
    d_w = 0.3 * exact_pp / syn.l_per_integral() / 3
    traj, _ = short(4, frames=100001, cation_extra_walk_nm2_per_ps=d_w)
    g = a.gap_terms(traj, a.T_K, "Li", "PF6", plateau_ps=WINDOW, max_lag_ps=MAX_LAG, n_blocks=5)
    assert g["terms"]["L_pp"]["consistency"]["mean"] / exact_pp == pytest.approx(0.3, abs=0.15)
    assert g["path_mismatch_nm"]["Li"]["max"] > 0.1


def test_the_bridge_chain_writes_velocities_whose_trapezoid_integral_is_the_position() -> None:
    """README section 10, part A. With the bridge's splitting O(½) B(½) A(1) F B(½) O(½) the step's change of
    position is dt (v_n + v_{n+1})/2 + dt²(a_n − a_{n+1})/4 up to second order in ξ dt: the thermostat's first-order
    terms cancel between the closing and the opening O(½). Velocities taken before the closing O(½) would leave them.
    Barycentric species sums, so the centre-of-mass removal every 100 steps (a uniform shift) drops out exactly.
    A strong chain (τ = 0.02 ps) from twice the temperature makes ξ dt/2 about 10⁻²."""
    rng = np.random.default_rng(5)
    run = syn.nhc_corrugated(rng, n_cation=12, n_anion=12, steps=3000, every=1, tau_ps=0.02,
                             start_temperature_K=2 * syn.T_K)  # fmt: skip
    m = run["masses"]
    dt = 0.001

    def species_sum(q: np.ndarray) -> np.ndarray:
        bary = np.einsum("fad,a->fd", q, m / m.sum())
        return q[:, :12].sum(axis=1) - 12 * bary

    r, acc = species_sum(run["x"]), species_sum(run["a"])
    telescope = dt * dt / 4 * (acc[0] - acc)
    resid = {}
    for key in ("v", "v_pre"):
        path = a.trapezoid_path(species_sum(run[key]), dt)
        resid[key] = np.abs(r - r[0] - path - telescope).max()
    travel = np.abs(np.diff(r, axis=0)).sum()
    assert resid["v"] < 1e-5 * travel
    assert resid["v_pre"] > 30 * resid["v"]


def test_green_kubo_equals_einstein_on_one_trajectory_of_the_bridge_chain() -> None:
    """The same chain at τ = 0.1 ps, frames every 10 steps: positions and velocities of one thermostatted trajectory
    are consistent (the consistency term is nil), so Green–Kubo and Einstein differ only by the kernel and edge
    terms of finite blocks."""
    rng = np.random.default_rng(6)
    run = syn.nhc_corrugated(rng, n_cation=16, n_anion=16, steps=42000, every=10)
    g = a.gap_terms(run["trajectory"], a.T_K, "Li", "PF6", plateau_ps=(1.0, 2.0), max_lag_ps=2.0, n_blocks=5)
    t = g["terms"]["L_pp"]
    assert t["einstein"]["mean"] > 0
    assert abs(t["consistency"]["mean"]) < 0.01 * t["einstein"]["mean"]
    assert abs(t["consistency"]["mean"]) < 0.1 * t["edge"]["sem"]


def test_the_kernel_term_from_a_result_file_is_the_block_mean_of_the_trajectory_terms() -> None:
    """README section 10, part B: the kernel is linear, so applied to the stored block-mean running integral it gives
    the mean of the per-block kernel terms (here the stored lags are every lag: n_lag // 200 = 1)."""
    gfr = _load("gap_from_results")
    traj, _ = short(7)
    t = terms(traj)
    gk = a.onsager_green_kubo(traj, a.T_K, "Li", "PF6", plateau_ps=WINDOW, max_lag_ps=MAX_LAG, n_blocks=5)
    for name in ("L_pp", "L_mm", "L_pm"):
        split = gfr.kernel_split(gk["running"][name]["lag_ps"], gk["running"][name]["mean"], WINDOW)
        assert split["kernel"] == pytest.approx(t[name]["kernel"]["mean"], rel=1e-9, abs=1e-9 * abs(split["uniform"]))
        assert split["uniform"] == pytest.approx(t[name]["gk"]["mean"], rel=1e-9)


def test_the_diagnosis_runs_end_to_end_on_an_h5md_segment(tmp_path: Path, monkeypatch) -> None:
    """`analyze.py --diagnose nvt-long OUT.json` on a written trajectory: 20 ps skipped, then 20 blocks of at least
    four times the 10 ps lag; the terms add up and C2's Green–Kubo value is reproduced."""
    import json

    ta = _load("test_analyze")
    dt = 0.01
    frames = int((a.SKIP_PS + 20 * 4 * a.MAX_LAG_PS) / dt) + 100
    times, x, v = ta.ou_trajectory(frames, dt, seed=11)
    out = tmp_path / "runs" / "nvt-long" / "out"
    out.mkdir(parents=True)
    ta.write_h5md(out / "trajectory.h5", ta.doc(), times, x, v)
    monkeypatch.setattr(a, "HERE", tmp_path)
    assert a.main(["--diagnose", "nvt-long", str(tmp_path / "gap.json")]) == 0
    res = json.loads((tmp_path / "gap.json").read_text())
    assert res["time_ps"][0] == pytest.approx(a.SKIP_PS)
    assert set(res["gap"]) == {"5", "20"}
    for nb in ("5", "20"):
        t = res["gap"][nb]["terms"]["L_pp"]
        assert len(t["total"]["blocks"]) == int(nb)
        parts = t["kernel"]["mean"] + t["edge"]["mean"] + t["consistency"]["mean"]
        assert parts == pytest.approx(t["total"]["mean"], rel=1e-9, abs=1e-9 * abs(t["einstein"]["mean"]))
    assert res["gap"]["5"]["terms"]["L_pp"]["gk"]["mean"] == pytest.approx(
        res["C2_reference"]["green_kubo"]["L_pp"]["mean"], rel=1e-9
    )
    assert res["gap"]["5"]["window_lags_ps"] == pytest.approx([5.0, 10.0])
    assert "species" in res["label_check_10fs_info"]
