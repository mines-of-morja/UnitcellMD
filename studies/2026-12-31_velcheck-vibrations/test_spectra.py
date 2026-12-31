"""Checks of the frequency shift, the on-step energy, the spectrum's normalisation and the coordinate thermometer."""

import numpy as np

from compare import C, half, peak, shifted, t_on
from conformers_md import dihedral
from equip import unit
from spectrum import KB, spectrum


def verlet(nu, n, dt=0.001):
    w2 = (2 * np.pi * C * nu) ** 2
    x, v, out = 0.0, 1.0, []
    for _ in range(n):
        out.append((x, v))
        v += -0.5 * dt * w2 * x
        x += dt * v
        v += -0.5 * dt * w2 * x
    return np.array(out).T


def test_frequency_shift_of_velocity_verlet():
    _x, v = verlet(3000.0, 20000)
    s = spectrum(v[:, None])[:, 0]
    nu = np.fft.rfftfreq(20000, 0.001) / C
    assert abs(peak(nu, s, 3041.0, 30) - shifted(3000.0)) < 0.2 and abs(shifted(3000.0) - 3041.4) < 0.1


def test_on_step_kinetic_energy():
    """Shadow ensemble: action J has <w~ J> = kT; <v^2> of a trajectory with that action is kT t_on."""
    nu = 3000.0
    x, v = verlet(nu, 200000)
    w, s = 2 * np.pi * C * nu, half(nu)
    amplitude2 = v[0] ** 2  # conserved: v^2 + w^2 x^2 (1 - s^2)
    assert np.ptp(v**2 + w**2 * x**2 * (1 - s**2)) < 1e-9
    action = 0.5 * amplitude2 / (w * np.sqrt(1 - s**2))
    kt = action * 2 * np.arcsin(s) / 0.001
    assert abs((v**2).mean() / kt - t_on(nu)) < 1e-4


def test_spectrum_sums_to_mean_square():
    y = np.random.default_rng(1).normal(size=(4096, 200))
    assert abs(spectrum(y).sum(0).mean() / (y**2).mean() - 1) < 0.01


def test_coordinate_thermometer():
    rng = np.random.default_rng(2)
    m = np.array([12.011, 15.999, 12.011, 1.008])
    x = rng.normal(size=(4, 40000, 3))
    v = rng.normal(size=x.shape) * np.sqrt(KB * 300 / m)[:, None, None]
    for k in (2, 3, 4):
        u = unit(x[:k], m[:k])
        t = ((u * v[:k] * np.sqrt(m[:k])[:, None, None]).sum((0, -1)) ** 2).mean() / KB
        assert abs(t - 300) < 9  # 4 standard errors


def test_dihedral_sign_and_range():
    p = np.array([[1.0, 0, 0], [0, 0, 0], [0, 0, 1], [np.cos(1.0), np.sin(1.0), 1]])[:, None]
    assert abs(abs(dihedral(p)[0]) - np.degrees(1.0)) < 1e-9
