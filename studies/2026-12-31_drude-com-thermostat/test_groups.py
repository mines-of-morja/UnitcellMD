"""The two-group thermostat: the split is exact, only the right motions are scaled, the chain is canonical and conserves energy."""

import numpy as np
import pytest

from groups import KB, Chain, GroupThermostat


def small_system(rng):
    mol = np.repeat(np.arange(30), 4)  # 30 molecules of 4 atoms, 2 atoms per molecule with a Drude particle
    cores = np.flatnonzero(np.arange(120) % 4 < 2)
    m = np.where(np.isin(np.arange(120), cores), 12.0 - 0.4, 1.0)
    masses, owner = np.r_[m, np.full(len(cores), 0.4)], np.r_[np.arange(120), cores]
    return GroupThermostat(masses, owner, mol, 300.0, 0.2), masses, owner, rng.normal(size=(len(masses), 3))


def test_kinetic_energy_splits_exactly():
    g, m, owner, v = small_system(np.random.default_rng(1))
    _, _, kc, ki = g.split(v)
    rel = v[120:] - v[owner[120:]]
    mu = m[120:] * m[owner[120:]] / (m[120:] + m[owner[120:]])
    total = 0.5 * (m[:, None] * v**2).sum()
    assert kc + ki + 0.5 * (mu[:, None] * rel**2).sum() == pytest.approx(total, rel=1e-13)


def test_scaling_acts_on_its_group_only():
    g, _, owner, v = small_system(np.random.default_rng(2))
    kc, ki = g.split(v)[2:]
    g.centres.propagate, g.internal.propagate = lambda *_: 1.1, lambda *_: 0.9
    w = g.apply(v, 0.01)
    assert g.split(w)[2] == pytest.approx(1.21 * kc, rel=1e-12)
    assert g.split(w)[3] == pytest.approx(0.81 * ki, rel=1e-12)
    np.testing.assert_allclose(w[120:] - w[owner[120:]], v[120:] - v[owner[120:]], atol=1e-13)  # core–Drude motion untouched


def test_total_momentum_stays_zero():
    g, m, _, v = small_system(np.random.default_rng(3))
    v -= (m[:, None] * v).sum(0) / m.sum()
    np.testing.assert_allclose((m[:, None] * g.apply(v, 0.01)).sum(0), 0.0, atol=1e-10)


def test_state_round_trip():
    g, _, _, v = small_system(np.random.default_rng(4))
    v = g.apply(v, 0.01)
    h = small_system(np.random.default_rng(4))[0]
    h.set_state(g.state())
    np.testing.assert_array_equal(g.apply(v, 0.01), h.apply(v, 0.01))
    assert g.energy() == h.energy()


def oscillators(dt, steps, seed=5):
    """64 harmonic oscillators (3 to 40 rad/ps) under one chain; velocity Verlet with the chain between steps."""
    rng, t, m, n = np.random.default_rng(seed), 300.0, 10.0, 64
    w = np.linspace(3.0, 40.0, n)
    x, v = rng.normal(size=n) * np.sqrt(KB * t / m) / w, rng.normal(size=n) * np.sqrt(KB * t / m)
    c, ke, e = Chain(n, t, 0.2), [], []
    for _ in range(steps):
        v *= c.propagate(0.5 * m * (v**2).sum(), dt / 2)
        v -= 0.5 * dt * w**2 * x
        x = x + dt * v
        v -= 0.5 * dt * w**2 * x
        v *= c.propagate(0.5 * m * (v**2).sum(), dt / 2)
        k = 0.5 * m * (v**2).sum()
        ke.append(k)
        e.append(k + 0.5 * m * (w**2 * x**2).sum() + c.energy())
    return np.array(ke) * 2 / (n * KB), np.array(e)


def test_chain_conserves_energy_and_is_canonical():
    t1, e1 = oscillators(0.001, 50000)
    _, e2 = oscillators(0.002, 25000)
    # eight runs of 150 ps gave 299.1 ± 0.6 K, 1.8 K apart (README §3); 50 ps scatter by about 3 K
    assert t1[5000:].mean() == pytest.approx(300.0, abs=10.0)
    assert t1[5000:].std() == pytest.approx(300.0 * np.sqrt(2 / 64), rel=0.15)
    assert np.std(e1) < 0.1 and 3.0 < np.std(e2) / np.std(e1) < 5.0  # the error goes with the square of the step


def test_degrees_of_freedom():
    g = small_system(np.random.default_rng(6))[0]
    assert (g.centres.dof, g.internal.dof) == (3 * 30 - 3, 3 * 120 - 3 * 30)


def test_verdict_limits():
    from reading import verdict

    assert verdict(0.9, 0.3, 3.0).startswith("passed") and verdict(-1.1, 0.6, 0.5).startswith("passed")
    assert verdict(5.0, 0.6, 3.0).endswith("not at the target") and verdict(-1.5, 0.5, 3.0).startswith("failed")
    assert verdict(0.0, 0.3, 4.0).endswith("than in arm L")
