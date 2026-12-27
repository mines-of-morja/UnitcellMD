"""Known answers for rigid.py (README §4, Step 0): the rigid-body forms against plain linear algebra.

    ../../ucmd-analysis/.venv/bin/python -m pytest test_rigid.py
"""

from __future__ import annotations

import math
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).parent))
import rigid

M_WATER = np.array([15.9994, 1.008, 1.008])  # amu, IUPAC conventional (the set's masses)
HOH = math.acos(-1.0 / 3.0)  # SPC/E: tetrahedral angle, O-H 0.1 nm


def water(rng: np.random.Generator) -> np.ndarray:
    """One SPC/E geometry, randomly rotated and placed (nm)."""
    local = np.array([[0.0, 0.0, 0.0],
                      [0.1 * math.sin(HOH / 2), 0.1 * math.cos(HOH / 2), 0.0],
                      [-0.1 * math.sin(HOH / 2), 0.1 * math.cos(HOH / 2), 0.0]])  # fmt: skip
    q, _ = np.linalg.qr(rng.normal(size=(3, 3)))
    return local @ q.T + rng.uniform(0, 3, size=3)


def rigid_velocities(x: np.ndarray, rng: np.random.Generator) -> tuple[np.ndarray, np.ndarray]:
    w = rng.normal(0, 20, size=3)  # rad/ps, the size of thermal rotation at 298 K
    com = (M_WATER[:, None] * x).sum(0) / M_WATER.sum()
    return rng.normal(0, 0.5, size=3) + np.cross(w, x - com), w


def projector_reference(x: np.ndarray, f: np.ndarray, m: np.ndarray) -> np.ndarray:
    """f_perp = f - G^T (G M^-1 G^T)^-1 G M^-1 f, G the Jacobian of the three distance constraints."""
    pairs = [(0, 1), (0, 2), (1, 2)]
    g = np.zeros((3, 9))
    for row, (i, j) in enumerate(pairs):
        d = x[i] - x[j]
        g[row, 3 * i:3 * i + 3] = d
        g[row, 3 * j:3 * j + 3] = -d
    minv = np.repeat(1.0 / m, 3)
    ff = f.ravel()
    lam = np.linalg.solve(g @ (minv[:, None] * g.T), g @ (minv * ff))
    return (ff - g.T @ lam).reshape(3, 3)


def test_projected_force_norm_equals_the_constraint_projection():
    rng = np.random.default_rng(1)
    for _ in range(20):
        x = water(rng)
        f = rng.normal(0, 1000, size=(3, 3))  # kJ/mol/nm
        perp = projector_reference(x, f, M_WATER)
        expected = float(np.sum(perp**2 / M_WATER[:, None]))
        v = np.zeros((3, 3))
        proj, _ = rigid.body_terms(x[None], v[None], f[None], M_WATER)
        assert proj[0] == pytest.approx(expected, rel=1e-10)


def test_constraint_force_at_rest_is_minus_the_parallel_force():
    rng = np.random.default_rng(2)
    x = water(rng)
    f = rng.normal(0, 1000, size=(3, 3))
    parallel = f - projector_reference(x, f, M_WATER)
    fc = rigid.constraint_forces(x[None], np.zeros((1, 3, 3)), f[None], M_WATER)[0]
    np.testing.assert_allclose(fc, -parallel, rtol=0, atol=1e-9 * np.abs(f).max())
    _, cnorm = rigid.body_terms(x[None], np.zeros((1, 3, 3)), f[None], M_WATER)
    assert cnorm[0] == pytest.approx(float(np.sum(parallel**2 / M_WATER[:, None])), rel=1e-10)


def test_constraint_forces_keep_the_body_rigid():
    """Zero net force and torque, and d^2|r_ij|^2/dt^2 = 0: r_ij.a_ij = -|v_ij|^2 for every pair."""
    rng = np.random.default_rng(3)
    for _ in range(20):
        x = water(rng)
        v, _ = rigid_velocities(x, rng)
        f = rng.normal(0, 1000, size=(3, 3))
        fc = rigid.constraint_forces(x[None], v[None], f[None], M_WATER)[0]
        com = (M_WATER[:, None] * x).sum(0) / M_WATER.sum()
        assert np.abs(fc.sum(0)).max() < 1e-8 * np.abs(f).max()
        assert np.abs(np.cross(x - com, fc).sum(0)).max() < 1e-9 * np.abs(f).max()
        a = (f + fc) / M_WATER[:, None]
        for i, j in ((0, 1), (0, 2), (1, 2)):
            lhs = float(np.dot(x[i] - x[j], a[i] - a[j]))
            assert lhs == pytest.approx(-float(np.sum((v[i] - v[j]) ** 2)), rel=1e-9, abs=1e-9)


def test_angular_velocity_is_recovered():
    rng = np.random.default_rng(4)
    x = water(rng)
    v, w = rigid_velocities(x, rng)
    np.testing.assert_allclose(rigid.angular_velocities(x[None], v[None], M_WATER)[0], w, rtol=1e-10)


def test_minimum_image_makes_a_split_molecule_whole():
    rng = np.random.default_rng(5)
    x = water(rng)
    x[:, 0] += 3.0 - x[0, 0] - 0.01  # O just inside the box edge at 3 nm
    box = np.array([3.0, 3.0, 3.0])
    wrapped = x - box * np.floor(x / box)
    f = rng.normal(0, 1000, size=(3, 3))
    v, _ = rigid_velocities(x, rng)
    whole = rigid.body_terms(x[None], v[None], f[None], M_WATER)
    split = rigid.body_terms(rigid.unwrap(wrapped[None], box), v[None], f[None], M_WATER)
    np.testing.assert_allclose(split, whole, rtol=1e-9)


def system_doc(n_water: int, n_salt: int, water_constraints: int = 3) -> dict:
    pairs = [(0, 1), (0, 2), (1, 2)][:water_constraints]
    return {
        "components": [{"molecule_type": "Na", "count": n_salt},
                       {"molecule_type": "Cl", "count": n_salt},
                       {"molecule_type": "water", "count": n_water}],
        "molecule_types": {
            "Na": {"atoms": [{"mass_amu": 22.98977}], "bonds": []},
            "Cl": {"atoms": [{"mass_amu": 35.453}], "bonds": []},
            "water": {"atoms": [{"mass_amu": float(m)} for m in M_WATER],
                      "bonds": [{"atoms": [0, 1]}, {"atoms": [0, 2]}],
                      "constraints": [{"atoms": list(p), "length_nm": 0.1} for p in pairs]},
        },
    }  # fmt: skip


def test_layout_counts_constraints_and_refuses_flexible_molecules():
    lay = rigid.Layout.from_system(system_doc(4, 2))
    assert lay.n_constraints == 12 and lay.n_atoms == 16
    assert lay.n_dof == 3 * 16 - 12 - 3
    assert [b.shape for b in lay.bodies] == [(4, 3)]
    assert list(lay.singles) == [0, 1, 2, 3]
    assert lay.n_molecules == 8
    with pytest.raises(ValueError, match="not rigid"):
        rigid.Layout.from_system(system_doc(4, 2, water_constraints=2))


def thermal_frame(lay: rigid.Layout, temperature: float, rng: np.random.Generator, force_scale: float):
    """Positions, Maxwell-Boltzmann velocities on the rigid manifold, random forces."""
    k_t = rigid.K_B * temperature
    n = lay.n_atoms
    m = lay.masses
    x = np.zeros((n, 3))
    v = np.zeros((n, 3))
    for s in lay.singles:
        x[s] = rng.uniform(0, 3, 3)
        v[s] = rng.normal(0, math.sqrt(k_t / m[s]), 3)
    for body in lay.bodies:
        mb = m[body[0]]
        for idx in body:
            xi = water(rng)
            com = (mb[:, None] * xi).sum(0) / mb.sum()
            r = xi - com
            inertia = sum(mk * (np.dot(rk, rk) * np.eye(3) - np.outer(rk, rk))
                          for mk, rk in zip(mb, r, strict=True))  # fmt: skip
            ang = rng.multivariate_normal(np.zeros(3), k_t * inertia)
            w = np.linalg.solve(inertia, ang)
            vcom = rng.normal(0, math.sqrt(k_t / mb.sum()), 3)
            x[idx] = xi
            v[idx] = vcom + np.cross(w, r)
    f = rng.normal(0, force_scale, size=(n, 3))
    return x, v, f


def test_temperatures_of_a_thermal_rigid_ensemble():
    lay = rigid.Layout.from_system(system_doc(300, 30))
    rng = np.random.default_rng(6)
    stats = [rigid.frame_stats(*thermal_frame(lay, 298.15, rng, 0.0), np.array([3.0] * 3), lay, 0.002)
             for _ in range(40)]  # fmt: skip
    t_on = np.mean([s["T_on_K"] for s in stats])
    t_com = np.mean([s["T_com_K"] for s in stats])
    # 40 frames of 1977 (T_on) and 1077 (T_com) degrees of freedom: SE 1.5 and 2.0 K
    assert abs(t_on - 298.15) < 6.0 and abs(t_com - 298.15) < 11.0
    assert all(s["dT_half_K"] == 0.0 and s["half_T_c_K"] >= 0.0 for s in stats)


def test_dt_half_and_t_c_against_linear_algebra():
    lay = rigid.Layout.from_system(system_doc(5, 2))
    rng = np.random.default_rng(7)
    x, v, f = thermal_frame(lay, 298.15, rng, 1000.0)
    s = rigid.frame_stats(x, v, f, np.array([3.0] * 3), lay, 0.002)
    m = lay.masses
    proj = sum(float(np.sum(f[i] ** 2) / m[i]) for i in lay.singles)
    for idx in lay.bodies[0]:
        perp = projector_reference(x[idx], f[idx], m[idx])
        proj += float(np.sum(perp**2 / m[idx][:, None]))
    dt = 0.002
    assert s["dT_half_K"] == pytest.approx(dt * dt * proj / (4 * lay.n_dof * rigid.K_B), rel=1e-9)
    raw = float(np.sum(f**2 / m[:, None]))
    assert s["dT_half_raw_K"] == pytest.approx(dt * dt * raw / (4 * lay.n_dof * rigid.K_B), rel=1e-12)
    fc = np.concatenate([rigid.constraint_forces(x[b][None], v[b][None], f[b][None], m[b])[0]
                         for b in lay.bodies[0]])  # fmt: skip
    mm = np.concatenate([m[b] for b in lay.bodies[0]])
    expect = dt * dt * float(np.sum(fc**2 / mm[:, None])) / (8 * lay.n_dof * rigid.K_B)
    assert s["half_T_c_K"] == pytest.approx(expect, rel=1e-9)
    # without velocities the unprojected sum splits exactly into the projected and the parallel part
    s0 = rigid.frame_stats(x, np.zeros_like(v), f, np.array([3.0] * 3), lay, 0.002)
    assert s0["dT_half_raw_K"] == pytest.approx(s0["dT_half_K"] + 2 * s0["half_T_c_K"], rel=1e-9)


def test_block_statistics_and_tolerance():
    se = rigid.block_se(np.r_[np.zeros(50), np.ones(50)], 10)
    assert se == pytest.approx(np.std([0] * 5 + [1] * 5, ddof=1) / math.sqrt(10))
    assert rigid.within(0.4, 0.1) and rigid.within(0.9, 0.5) and not rigid.within(0.6, 0.2)


def write_h5md(path: Path, doc: dict, frames: list, dt_ps: float = 1.0, forces: bool = True) -> None:
    """A minimal H5MD file of the spec's layout (the groups rigid.py reads)."""
    import json

    import h5py

    lay = rigid.Layout.from_system(doc)
    steps = np.arange(len(frames)) * 500
    with h5py.File(path, "w") as fh:
        fh["parameters/ucmd/system_json"] = json.dumps(doc)
        g = fh.create_group("particles/all")
        g["mass"] = lay.masses
        groups = [("position", 0), ("velocity", 1)] + ([("force", 2)] if forces else [])
        for name, k in groups:
            g[f"{name}/step"] = steps
            g[f"{name}/time"] = steps * dt_ps / 500
            g[f"{name}/value"] = np.array([fr[k] for fr in frames], dtype=np.float32)
        g["box/edges/step"] = steps
        g["box/edges/value"] = np.array([np.eye(3) * 3.0] * len(frames))


def test_trajectory_readers_agree_with_frame_stats(tmp_path):
    doc = system_doc(20, 4)
    lay = rigid.Layout.from_system(doc)
    rng = np.random.default_rng(8)
    frames = [thermal_frame(lay, 298.15, rng, 1000.0) for _ in range(12)]
    path = tmp_path / "t.h5"
    write_h5md(path, doc, frames)
    stats = rigid.trajectory_stats(str(path), 0.002, 2.0)  # frames at 2..11 ps
    assert len(stats["time_ps"]) == 10 and stats["n_dof"] == lay.n_dof
    f32 = [tuple(np.asarray(a, dtype=np.float32) for a in fr) for fr in frames[2:]]
    direct = [rigid.frame_stats(*fr, np.array([3.0] * 3), lay, 0.002) for fr in f32]
    for key in ("T_on_K", "T_com_K", "dT_half_K", "half_T_c_K", "dT_half_raw_K"):
        np.testing.assert_allclose(stats[key], [d[key] for d in direct], rtol=1e-9)
    temps = rigid.velocity_temperatures(str(path), 2.0)
    np.testing.assert_allclose(temps["T_on_K"], stats["T_on_K"], rtol=1e-12)
    np.testing.assert_allclose(temps["T_com_K"], stats["T_com_K"], rtol=1e-12)
    assert temps["counts"] == {"Na": 4, "Cl": 4, "water": 20}
    s = rigid.summary(stats)
    assert s["frames"] == 10 and set(s["T_com_K"]) == {"mean", "se"}


def test_step0_needs_forces_but_the_production_check_does_not(tmp_path):
    doc = system_doc(20, 4)
    lay = rigid.Layout.from_system(doc)
    rng = np.random.default_rng(9)
    path = tmp_path / "noforce.h5"
    write_h5md(path, doc, [thermal_frame(lay, 298.15, rng, 0.0) for _ in range(3)], forces=False)
    with pytest.raises(ValueError, match="no force"):
        rigid.trajectory_stats(str(path), 0.002, 0.0)
    assert len(rigid.velocity_temperatures(str(path), 0.0)["T_com_K"]) == 3
