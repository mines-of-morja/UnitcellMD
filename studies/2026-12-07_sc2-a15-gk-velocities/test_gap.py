"""Tests of README section 10 (the L++ gap of C2) on synthetic data with known answers. Needs the ucmd-analysis venv:

    ucmd-analysis/.venv/bin/python -m pytest ../UnitcellMD-wtsc2/studies/2026-12-07_sc2-a15-gk-velocities
"""

import importlib.util
import json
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


def test_the_diagnosis_runs_end_to_end_on_an_h5md_segment(tmp_path: Path, monkeypatch, capsys) -> None:
    """`analyze.py --diagnose nvt-long OUT.json` on a written trajectory: 20 ps skipped, then 20 blocks of at least
    four times the 10 ps lag; the terms add up and C2's Green–Kubo value is reproduced. The printed summary carries
    everything the verdict reads: both block counts and the Li⁺ path mismatch."""
    import json

    ta = _load("test_analyze")
    dt = 0.01
    frames = int((a.SKIP_PS + 20 * 4 * a.MAX_LAG_PS) / dt) + 100
    times, x, v = ta.ou_trajectory(frames, dt, seed=11)
    out = tmp_path / "runs" / "nvt-long" / "out"
    out.mkdir(parents=True)
    ta.write_h5md(out / "trajectory.h5", ta.doc(), times, x, v)
    monkeypatch.setattr(a, "HERE", tmp_path)
    write_reference(tmp_path, frames - round(a.SKIP_PS / dt), [a.SKIP_PS, times[-1]])
    assert a.main(["--diagnose", "nvt-long", str(tmp_path / "gap.json")]) == 0
    res = json.loads((tmp_path / "gap.json").read_text())
    assert res["verdict"]["outcome"] in ("a", "b", "c")
    printed = capsys.readouterr().out
    for nb in ("5", "20"):
        mismatch = res["gap"][nb]["path_mismatch_nm"]["Li"]["max"]
        assert f"L_pp, {nb} blocks:" in printed and f"Li+ path mismatch {mismatch:.3f} nm" in printed
    assert f"verdict (README section 10 E): ({res['verdict']['outcome']})" in printed
    assert res["analysis"]["script"].endswith("analyze.py") and "ucmd_analysis_git" in res["analysis"]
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


def write_reference(here: Path, frames: int, time_ps: list[float], **provenance: str) -> None:
    """A result file of section 9 as the diagnosis reads it: frames, their times and the engine's provenance."""
    (here / "result").mkdir(exist_ok=True)
    doc = {"frames": frames, "time_ps": [float(t) for t in time_ps], "provenance": {"engine_version": "synthetic"}}
    doc["provenance"].update(provenance)
    (here / "result" / "sc2_a15_long.json").write_text(json.dumps(doc))


def gap_result(c5: float, c20: float, sem20: float, li_path_nm: float) -> dict:
    """A diagnosis reduced to what the verdict reads; consistency in 1/(J m s), the path in nm."""

    def one(mean: float, sem: float) -> dict:
        return {
            "terms": {"L_pp": {"consistency": {"mean": mean, "sem": sem}}},
            "path_mismatch_nm": {"Li": {"max": li_path_nm}, "PF6": {"max": 9.9}},
        }

    return {"5": one(c5, 0.05e36), "20": one(c20, sem20)}


def test_the_verdict_applies_the_rule_fixed_in_section_10e() -> None:
    """README section 10 E as amended by the author on 2026-12-27, before any run: (a) |consistency| ≤ 0.2 (5-block
    mean), its 20-block SEM ≤ 0.1 and a Li⁺ path mismatch < 0.5 nm; (b) consistency ≥ 0.66 (5-block mean) and its
    20-block mean beyond 3 of its SEM; (c) anything else. Only the cation's path counts. Units: 10³⁶ (J m s)⁻¹."""
    small, large, sem_max, u = a.GAP_CONSISTENCY_SMALL, a.GAP_CONSISTENCY_LARGE, a.GAP_CONSISTENCY_SEM_20_MAX, 1e36
    assert (small, large, sem_max, a.GAP_PATH_MAX_NM, a.GAP_SEM_20) == pytest.approx(
        (0.2 * u, 0.66 * u, 0.1 * u, 0.5, 3.0), rel=1e-15
    )
    cases = [
        (-0.05 * u, -0.05 * u, 0.02 * u, 0.10),  # the expectation: minus the 10 fs aliasing
        (small, small, 0.02 * u, 0.49),  # the bounds of (a) are inclusive for the consistency
        (-small, -small, 0.02 * u, 0.10),
        (0.05 * u, 0.05 * u, 0.02 * u, 0.50),  # a path mismatch of 0.5 nm is not below it
        (0.21 * u, 0.21 * u, 0.02 * u, 0.10),  # between the bands
        (large, large, large / 3.3, 0.10),  # 3.3 SEM with 20 blocks
        (large, large, large / 2.9, 0.10),  # 2.9 SEM: not beyond 3
        (0.65 * u, 0.65 * u, 0.01 * u, 0.10),  # below half the gap, however firm
        (1.00 * u, 1.00 * u, 0.10 * u, 2.00),  # with jumps of the positions: still (b)
        (large, large, 0.0, 0.10),  # no scatter at all: beyond any SEM
        (-0.70 * u, -0.70 * u, 0.10 * u, 0.10),  # positions behind the velocities: no rule of its own
        (0.10 * u, 0.10 * u, 0.50 * u, 0.10),  # inside the band but 0.1 ± 0.5: not (a) (amendment of 2026-12-27)
        (0.10 * u, 0.10 * u, sem_max, 0.10),  # an SEM of 0.1 is allowed
        (0.10 * u, 0.10 * u, 0.11 * u, 0.10),
    ]
    out = [a.verdict(gap_result(*case))["outcome"] for case in cases]
    assert out == ["a", "a", "a", "c", "c", "b", "c", "c", "b", "b", "c", "c", "a", "c"]


def test_the_diagnosis_reads_runs_elsewhere_and_refuses_another_trajectory(tmp_path: Path, monkeypatch, capsys):
    """`--runs` names the folder that holds nvt-long/ (the data stay where section 8 wrote them). The trajectory
    must be the one of section 9: a missing file, another frame count or another package hash is refused with
    exit 2 before the frames are read, and nothing is written."""
    ta = _load("test_analyze")
    dt = 0.01
    frames = round(a.SKIP_PS / dt) + 300
    times, x, v = ta.ou_trajectory(frames, dt, seed=12)
    out = tmp_path / "elsewhere" / "nvt-long" / "out"
    out.mkdir(parents=True)
    ta.write_h5md(out / "trajectory.h5", ta.doc(), times, x, v)
    monkeypatch.setattr(a, "HERE", tmp_path / "study")
    (tmp_path / "study").mkdir()
    result = tmp_path / "gap.json"
    runs = str(tmp_path / "elsewhere")

    assert a.main(["--diagnose", "nvt-long", str(result)]) == 2  # nothing in runs/ next to the script
    assert "--runs" in capsys.readouterr().err
    write_reference(tmp_path / "study", 100001, [20.0, 1020.0])  # section 9's run, not this file
    assert a.main(["--diagnose", "nvt-long", "--runs", runs, str(result)]) == 2
    assert "frames: 300 against 100001" in capsys.readouterr().err
    write_reference(tmp_path / "study", 300, [a.SKIP_PS, times[-1]], system_sha256="19e29a20")
    assert a.main(["--diagnose", "nvt-long", "--runs", runs, str(result)]) == 2
    assert "system_sha256" in capsys.readouterr().err
    assert not result.exists()
    # the same run: the identity is accepted (the 300 frames are then too short for the 10 ps lags)
    write_reference(tmp_path / "study", 300, [a.SKIP_PS, times[-1]])
    identity = a.trajectory_identity(out / "trajectory.h5")
    assert a.same_trajectory(identity, json.loads((tmp_path / "study/result/sc2_a15_long.json").read_text())) == []
    with pytest.raises(SystemExit):
        a.main(["--segment", "nvt-long", "--runs", runs, str(result)])  # --runs goes with --diagnose only


def test_the_committed_section_9_result_identifies_its_trajectory() -> None:
    """The reference the job on the workstation checks against: result/sc2_a15_long.json of section 9."""
    ref = json.loads((Path(__file__).with_name("result") / "sc2_a15_long.json").read_text())
    assert ref["frames"] == 100001
    assert ref["time_ps"] == pytest.approx([20.0, 1020.0], abs=1e-6)
    for key in a.IDENTITY_KEYS:
        assert ref["provenance"][key]
