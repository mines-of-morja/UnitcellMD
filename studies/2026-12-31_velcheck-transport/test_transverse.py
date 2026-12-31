"""A Maxwell liquid, G(t) = G exp(−t/τ), through both directions of the calculation: G → motion (memory.py) and motion → η(z) (relaxation.py)."""

import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from memory import transverse_msd
from relaxation import eta_z, msd_all, nnls
from transverse import AMU_PER_NM_PS_IN_MPAS, KB, msd

T, VOL, MASS, K2, TAU, G0 = 300.0, 73.0, 54000.0, 2.25, 4.0, 400.0  # K, nm³, amu, nm⁻², ps, amu/(nm ps²)
ETA = G0 * TAU * AMU_PER_NM_PS_IN_MPAS


def motion(dt=0.01, n=12000):
    return transverse_msd(G0 * np.exp(-np.arange(n) * dt / TAU), dt, K2, MASS / VOL, MASS * KB * T), dt


def test_long_time_slope_gives_the_viscosity():
    m, dt = motion()
    slope = (m[-1] - m[8000]) / ((len(m) - 1 - 8000) * dt) / 2
    assert abs(MASS / VOL * MASS * KB * T / (K2 * slope) * AMU_PER_NM_PS_IN_MPAS / ETA - 1) < 2e-3


def test_laplace_inversion_returns_the_maxwell_form():
    m, dt = motion()
    for z in (0.05, 0.1, 0.2):
        got = eta_z(m, dt, [z], K2, T, MASS, VOL)[0]
        assert abs(got / (ETA / (1 + z * TAU)) - 1) < 5e-3


def test_fft_msd_equals_direct_differences():
    x = np.cumsum(np.random.default_rng(1).standard_normal((3, 500)), axis=1)
    np.testing.assert_allclose(msd_all(x, 40)[:, 1:].T, msd(x, np.arange(1, 40)), rtol=1e-9)


def test_nnls_recovers_a_nonnegative_solution():
    A = np.random.default_rng(2).random((30, 5))
    x = np.array([0.0, 1.0, 0.0, 2.0, 0.5])
    np.testing.assert_allclose(nnls(A, A @ x), x, atol=1e-8)
