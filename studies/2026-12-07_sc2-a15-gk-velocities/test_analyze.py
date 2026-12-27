"""Tests of the SC-2 / A1.5 Q2 analysis on made-up data, written before the runs. Needs the ucmd-analysis venv:

    ucmd-analysis/.venv/bin/python -m pytest ../UnitcellMD-wtsc2/studies/2026-12-07_sc2-a15-gk-velocities
"""

import importlib.util
import json
import math
from pathlib import Path

import numpy as np
import pytest

spec = importlib.util.spec_from_file_location("sc2", Path(__file__).with_name("analyze.py"))
a = importlib.util.module_from_spec(spec)
spec.loader.exec_module(a)

BOX = 3.0


def doc() -> dict:
    """A cation of one atom, an anion of two unequal atoms, a neutral solvent of three: canonical order Li, PF6, S."""

    def mtype(q: int, atoms: list[tuple[str, float, float]]) -> dict:
        return {
            "formal_charge_e": q,
            "atoms": [{"name": n, "element": n, "mass_amu": m, "charge_e": ch} for n, m, ch in atoms],
            "bonds": [{"atoms": [0, k]} for k in range(1, len(atoms))],
        }

    return {
        "atom_count": 6 * 1 + 6 * 2 + 8 * 3,
        "cell_nm": [[BOX, 0, 0], [0, BOX, 0], [0, 0, BOX]],
        "molecule_types": {
            "Li": mtype(1, [("Li", 6.94, 0.8)]),
            "PF6": mtype(-1, [("P", 30.97, 0.5), ("F", 114.0, -1.3)]),
            "S": mtype(0, [("C", 12.0, 0.3), ("O", 16.0, -0.5), ("H", 1.0, 0.2)]),
        },
        "components": [
            {"molecule_type": "Li", "count": 6},
            {"molecule_type": "PF6", "count": 6},
            {"molecule_type": "S", "count": 8},
        ],
    }


def write_h5md(path: Path, d: dict, times: np.ndarray, x: np.ndarray, v: np.ndarray) -> None:
    import h5py

    steps = np.arange(len(times)) * 5
    with h5py.File(path, "w") as fh:
        for name, value in (("position", x), ("velocity", v)):
            g = fh.create_group(f"particles/all/{name}")
            g["step"], g["time"], g["value"] = steps, times, value.astype(np.float32)
        e = fh.create_group("particles/all/box/edges")
        e["step"], e["time"] = steps, times
        e["value"] = np.tile(np.eye(3) * BOX, (len(times), 1, 1))
        u = fh.create_group("parameters/ucmd")
        u["system_json"] = json.dumps(d)
        u.attrs["engine_version"] = "synthetic"


def ou_trajectory(frames: int, dt: float, seed: int) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Correlated Ornstein–Uhlenbeck atom velocities (a shared cation–anion part gives L_pm != 0); positions are
    their running sum. Used for the equivalence test only, so the positions need not be exact integrals."""
    rng = np.random.default_rng(seed)
    n = doc()["atom_count"]
    tau = 0.05
    f = math.exp(-dt / tau)
    v = np.zeros((frames, n, 3))
    shared = np.zeros(3)
    for k in range(1, frames):
        shared = f * shared + math.sqrt(1 - f * f) * rng.normal(size=3)
        v[k] = f * v[k - 1] + math.sqrt(1 - f * f) * rng.normal(size=(n, 3)) * 0.5
        v[k, :18] += 0.3 * shared * (1 - f)
    x = np.cumsum(v, axis=0) * dt + rng.uniform(0, BOX, (1, n, 3))
    return np.arange(frames) * dt, x, v


def test_centre_of_mass_reduction_read_in_chunks_gives_the_same_onsager_coefficients(tmp_path: Path) -> None:
    times, x, v = ou_trajectory(2200, 0.005, seed=3)
    path = tmp_path / "t.h5"
    write_h5md(path, doc(), times, x, v)
    kw = {"plateau_ps": (0.2, 0.5), "max_lag_ps": 0.5, "n_blocks": 5}
    full = a.onsager_green_kubo(a.read_h5md(path, start=100, velocities=True), a.T_K, "Li", "PF6", **kw)
    com = a.onsager_green_kubo(a.com_trajectory(path, 100, chunk=333), a.T_K, "Li", "PF6", **kw)
    for part in ("green_kubo", "einstein", "einstein_same_window", "difference"):
        for key, stat in full[part].items():
            assert com[part][key]["mean"] == pytest.approx(stat["mean"], rel=1e-9, abs=1e-12), (part, key)
    assert abs(full["green_kubo"]["L_pm"]["mean"]) > 0  # the shared part is there


def test_centre_of_mass_reading_holds_one_chunk_of_atoms_at_a_time(tmp_path: Path) -> None:
    """README section 5 promised a reduction 'on the way'; the code of sections 7 and 9 kept every chunk of atoms
    until the end, 34 GB for the 1 ns segment (README section 10 H). The reduction per chunk gives the same numbers,
    bit for bit, and its peak stays well below the trajectory of atoms in float64."""
    import tracemalloc

    d = doc()
    d["molecule_types"]["S"]["atoms"] *= 4  # twelve atoms per solvent, as heavy as the real system's 7036/594
    d["molecule_types"]["S"]["bonds"] = [{"atoms": [0, k]} for k in range(1, 12)]
    d["atom_count"] = 6 * 1 + 6 * 2 + 8 * 12
    frames, n = 2000, d["atom_count"]
    rng = np.random.default_rng(4)
    v = rng.normal(size=(frames, n, 3))
    x = np.cumsum(v, axis=0) * 0.005
    path = tmp_path / "t.h5"
    write_h5md(path, d, np.arange(frames) * 0.005, x, v)
    one = a.com_trajectory(path, 0, chunk=frames)
    tracemalloc.start()
    small = a.com_trajectory(path, 0, chunk=100)
    peak = tracemalloc.get_traced_memory()[1]
    tracemalloc.stop()
    np.testing.assert_array_equal(small.positions_nm, one.positions_nm)
    np.testing.assert_array_equal(small.velocities_nm_per_ps, one.velocities_nm_per_ps)
    atoms_float64 = 2 * frames * n * 3 * 8  # positions and velocities of every atom
    assert peak < 0.5 * atoms_float64, (peak, atoms_float64)


def harmonic_trajectory(frames: int, h: float, omega: float, seed: int) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Every atom oscillates with exact derivative: x = x0 + A/omega sin(omega t + phi), v = A cos(omega t + phi),
    with A of the size of the thermal speed of the lightest molecule, so that r = (omega h)^2 / 6 at most."""
    rng = np.random.default_rng(seed)
    n = doc()["atom_count"]
    t = np.arange(frames) * h
    amp = rng.normal(0, 0.5, (1, n, 3))
    phi = rng.uniform(0, 2 * np.pi, (1, n, 3))
    w = omega * rng.uniform(0.5, 1.0, (1, n, 3))
    arg = w * t[:, None, None] + phi
    return t, rng.uniform(0, BOX, (1, n, 3)) + amp / w * np.sin(arg), amp * np.cos(arg)


def test_label_check_passes_a_consistent_trajectory_and_bounds_the_central_difference(tmp_path: Path) -> None:
    h = 0.005
    omega = 0.3 / h  # omega h = 0.3, a stiffer motion than the README's Li-O estimate (0.40 at 5 fs is the cage)
    times, x, v = harmonic_trajectory(400, h, omega, seed=5)
    path = tmp_path / "t.h5"
    write_h5md(path, doc(), times, x, v)
    check = a.label_check(a.com_trajectory(path, 0), a.T_K)
    assert check["pass"]
    for s in check["species"].values():
        assert s["longest_streak_above_1"] == 0


def test_label_check_fails_when_two_molecules_exchange_velocities(tmp_path: Path) -> None:
    times, x, v = harmonic_trajectory(400, 0.005, 0.3 / 0.005, seed=5)
    # the bridge's possible fault: velocities written in an order other than the positions', for one pair of
    # identical molecules (two solvents, atoms 18-20 and 21-23), in every frame
    v = v.copy()
    v[:, 18:21], v[:, 21:24] = v[:, 21:24].copy(), v[:, 18:21].copy()
    # make the swap visible above the thermal scale: the solvent molecules move fast and in opposite directions
    v[:, 18:21] += 2.0
    v[:, 21:24] -= 2.0
    x = x.copy()
    x[:, 21:24] += 2.0 * times[:, None, None]
    x[:, 18:21] -= 2.0 * times[:, None, None]
    path = tmp_path / "t.h5"
    write_h5md(path, doc(), times, x, v)
    check = a.label_check(a.com_trajectory(path, 0), a.T_K)
    assert not check["pass"]
    assert check["species"]["S"]["longest_streak_above_1"] > a.LABEL_STREAK_MAX
    assert check["species"]["Li"]["longest_streak_above_1"] == 0


def stat(mean: float, sem: float) -> dict:
    return {"mean": mean, "sem": sem}


def test_implementation_and_thermostat_checks_apply_the_readme_bounds() -> None:
    keys = ("L_pp", "L_mm", "kappa_S_per_m", "t_plus_COM")
    gk = {
        "difference": {k: stat(0.022, 0.001) for k in keys},
        "einstein_same_window": {k: stat(1.0, 0.1) for k in keys},
    }
    assert a.implementation_check(gk)["pass"]  # 0.022 <= 3 * 0.001 + 0.02 = 0.023
    gk["difference"]["L_mm"] = stat(0.03, 0.001)
    assert not a.implementation_check(gk)["pass"]
    nvt = {"green_kubo": {"L_pp": stat(1.0, 0.1), "L_mm": stat(2.0, 0.1)}}
    nve = {"green_kubo": {"L_pp": stat(1.25, 0.1), "L_mm": stat(2.0, 0.1)}}
    assert a.thermostat_check(nvt, nve)["consistent"]  # 0.25 <= 2 * 0.141
    nve["green_kubo"]["L_pp"] = stat(1.3, 0.1)
    assert not a.thermostat_check(nvt, nve)["consistent"]


def test_long_segment_applies_c2_c3_c6_with_the_fixed_window_and_skips_c1(tmp_path: Path, monkeypatch) -> None:
    """README section 8: frames every 10 fs, the same window, lag and blocks; C1 is not applied."""
    dt = 0.01
    frames = int((a.SKIP_PS + 5 * 4 * a.MAX_LAG_PS) / dt) + 50  # 20 ps skipped, then 5 blocks of 4x the lag
    times, x, v = ou_trajectory(frames, dt, seed=8)
    out = tmp_path / "runs" / "nvt-long" / "out"
    out.mkdir(parents=True)
    write_h5md(out / "trajectory.h5", doc(), times, x, v)
    monkeypatch.setattr(a, "HERE", tmp_path)
    res = a.long_segment("nvt-long")
    assert "C1_label_check" not in res
    assert res["time_ps"][0] == pytest.approx(a.SKIP_PS)
    assert set(res["C3_plateau"]) >= {"L_pp", "L_mm"}
    assert res["C3_verdict"] in ("plateau resolved within 10 ps", "plateau not resolved within 10 ps")
    assert {"1", "2", "4"} <= {str(k) for k in res["C6_stride_study"]["L_pp"]}
    assert "pass" in res["C2_implementation"]
