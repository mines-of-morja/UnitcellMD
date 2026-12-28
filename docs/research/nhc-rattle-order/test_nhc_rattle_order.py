"""Tests of the toy port (nhc_rattle_order.py): constraints, projection, constraint force, thermostats.

Run: <python with NumPy and pytest> -m pytest -p no:cacheprovider docs/research/nhc-rattle-order
"""

from __future__ import annotations

import nhc_rattle_order as t
import numpy as np


def _model(n_mol: int = 8, seed: int = 1) -> t.Model:
    return t.Model.tethered(n_mol, np.random.default_rng(seed))


def test_the_start_geometry_is_a_stationary_point():
    model = _model()
    f, _ = model.forces(model.x0)
    m = t.MASSES[None, :, None]
    com = (m * model.x0).sum(1, keepdims=True) / t.MASSES.sum()
    assert np.abs(f.sum(1)).max() < 1e-9 * np.abs(f).max()
    assert np.abs(np.cross(model.x0 - com, f).sum(1)).max() < 1e-9 * np.abs(f).max()


def test_shake_puts_positions_on_the_constraints():
    model = _model()
    rng = np.random.default_rng(2)
    x_old = model.x0.copy()
    x_new = x_old + 0.002 * rng.standard_normal(x_old.shape)
    x, dx = t.shake(model, x_new, x_old)
    r = t.bond_vectors(x)
    rel = np.abs((r * r).sum(-1) - t.LENGTHS**2) / t.LENGTHS**2
    assert rel.max() < 1e-12
    np.testing.assert_allclose(x, x_new + dx, atol=1e-15)
    # internal corrections: the centre of mass does not move
    assert np.abs((dx * t.MASSES[None, :, None]).sum(1)).max() < 1e-14


def test_rattle_is_the_mass_weighted_projection():
    model = _model()
    rng = np.random.default_rng(3)
    v = rng.standard_normal(model.x0.shape)
    vt = t.rattle(model.x0, v)
    r = t.bond_vectors(model.x0)
    vr = t.bond_vectors(vt)
    assert np.abs((r * vr).sum(-1)).max() < 1e-12
    # Pythagoras in the mass metric, and idempotent
    k_all, k_t, k_n = t.kinetic(v), t.kinetic(vt), t.kinetic(v - vt)
    assert abs(k_all - k_t - k_n) < 1e-12 * k_all
    np.testing.assert_allclose(t.rattle(model.x0, vt), vt, atol=1e-13)
    # momentum is unchanged (internal forces)
    p0 = (v * t.MASSES[None, :, None]).sum(1)
    p1 = (vt * t.MASSES[None, :, None]).sum(1)
    np.testing.assert_allclose(p1, p0, atol=1e-12)


def test_rattle_multiplier_of_a_small_step_is_the_exact_constraint_force():
    """The velocity removed by R after the second half kick is −(Δt/2) g/m, g the exact force."""
    model = _model()
    rng = np.random.default_rng(4)
    v = t.rattle(model.x0, 1.5 * rng.standard_normal(model.x0.shape))
    f, _ = model.forces(model.x0)
    dt = 1e-6
    v1 = v + 0.5 * dt * f / t.MASSES[None, :, None]
    x1, dx = t.shake(model, model.x0 + dt * v1, model.x0)
    v1 = v1 + dx / dt
    f1, _ = model.forces(x1)
    v1 = v1 + 0.5 * dt * f1 / t.MASSES[None, :, None]
    g_rattle = (t.rattle(x1, v1) - v1) * t.MASSES[None, :, None] / (0.5 * dt)
    g_exact = t.constraint_forces(x1, t.rattle(x1, v1), f1)
    scale = np.abs(g_exact).max()
    assert np.abs(g_rattle - g_exact).max() < 1e-3 * scale


def test_nose_hoover_chain_conserves_its_extended_energy_with_r_first():
    """K + U + bath fluctuates as Δt² (velocity Verlet's shadow energy), with no drift of its own."""
    model = _model(n_mol=16)
    kt = t.BOLTZMANN_KJMOL_K * 298.15
    spread = []
    for dt in (0.5e-3, 0.25e-3):
        sim = t.Simulation(model, t.NoseHooverChain(298.15, 0.1, 3), dt, "r-first", seed=5)
        h = []
        for _ in range(round(1.0 / (dt * 1e3) * 1000)):  # 1 ps
            sim.step()
            h.append(sim.kinetic() + sim.u + sim.thermostat.bath_energy(model.dof))
        spread.append(np.ptp(h) / (model.dof * kt))
    assert 3.0 < spread[0] / spread[1] < 5.0
    assert spread[1] < 1e-3


def test_csvr_resamples_with_the_published_mean():
    rng = np.random.default_rng(6)
    dof, temp, tau, dt = 60.0, 300.0, 0.1, 0.001
    th = t.Csvr(temp, tau, rng)
    k_bar = 0.5 * dof * t.BOLTZMANN_KJMOL_K * temp
    k0 = 0.7 * k_bar
    out = []
    for _ in range(20000):
        v = np.full((1, 1, 3), 1.0)
        m = 2.0 * k0 / 3.0  # one atom with K = k0
        th_masses = np.array([m])
        th.apply(v, th_masses, dof, dt)
        out.append(0.5 * m * (v**2).sum())
    c = np.exp(-dt / tau)
    expected = c * k0 + (1 - c) * k_bar
    out = np.array(out)
    assert abs(out.mean() - expected) < 5 * out.std() / np.sqrt(out.size)
