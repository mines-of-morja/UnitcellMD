"""The split of the kinetic energy is right for pure motions and for equal temperatures."""

import numpy as np

from motion import KB, temperatures

RNG = np.random.default_rng(1)


def box(n_mol: int, n_at: int = 6):
    mol = np.repeat(np.arange(n_mol), n_at)
    x = RNG.normal(size=(len(mol), 3)) * 0.15 + (RNG.uniform(0, 5, (n_mol, 3)))[mol]
    return x, RNG.uniform(1, 16, len(mol)), mol


def test_translation_is_only_in_the_centres():
    x, m, mol = box(50)
    t = temperatures(x, RNG.normal(size=(50, 3))[mol], m, mol, False)
    assert t["centres_K"] > 0 and abs(t["rotation_K"]) < 1e-9 and abs(t["internal_K"]) < 1e-9


def test_rigid_rotation_is_only_in_the_rotation():
    x, m, mol = box(50)
    big = np.bincount(mol, weights=m)
    c = np.stack([np.bincount(mol, weights=m * x[:, k]) / big for k in range(3)], axis=1)
    t = temperatures(x, np.cross(RNG.normal(size=(50, 3))[mol], x - c[mol]), m, mol, False)
    assert t["rotation_K"] > 0 and abs(t["centres_K"]) < 1e-9 and abs(t["internal_K"]) < 1e-9


def test_equal_temperature_gives_three_equal_numbers():
    x, m, mol = box(20000)
    t = temperatures(x, RNG.normal(size=x.shape) * np.sqrt(KB * 300.0 / m)[:, None], m, mol, False)
    assert all(abs(v - 300.0) < 5.0 for v in t.values()), t


def test_half_step_readings():
    from half_step_reading import reading

    assert reading(1.2).startswith("time step") and reading(5.1).startswith("heat flow")
    assert reading(3.0).startswith("undecided") and reading(-25.0).startswith("not foreseen")
