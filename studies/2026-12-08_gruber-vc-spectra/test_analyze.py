"""Tests of analyze.py on synthetic data with known answers (run with the ucmd-analysis venv's pytest)."""

import numpy as np
from analyze import C_CM_PER_PS, classify, peak_position, vdos


def _oscillators(nu_cm1: float, n_frames: int, dt_ps: float, n_atoms: int, rng) -> np.ndarray:
    """Velocities of harmonic oscillators at nu_cm1 with random phases and directions."""
    t = np.arange(n_frames) * dt_ps
    omega = 2 * np.pi * nu_cm1 * C_CM_PER_PS
    phase = rng.uniform(0, 2 * np.pi, n_atoms)
    direction = rng.normal(size=(n_atoms, 3))
    return np.cos(omega * t[:, None] + phase[None, :])[:, :, None] * direction[None, :, :]


def test_vdos_peaks_at_known_frequencies_and_resolves_a_15_cm1_shift():
    rng = np.random.default_rng(1)
    dt, n = 0.002, 5000  # the segment's 2 fs frames, 10 ps windows
    masses = np.full(20, 12.0)
    for nu0 in (715.0, 730.0, 1780.0):
        v = _oscillators(nu0, n, dt, 20, rng) + 0.05 * rng.normal(size=(n, 20, 3))
        nu, s = vdos(v, masses, dt)
        assert abs(peak_position(nu, s, nu0 - 60, nu0 + 60) - nu0) < 0.5
    free = vdos(_oscillators(715.0, n, dt, 20, rng), masses, dt)
    bound = vdos(_oscillators(730.0, n, dt, 20, rng), masses, dt)
    shift = peak_position(*bound, 690, 760) - peak_position(*free, 690, 760)
    assert abs(shift - 15.0) < 0.5


def test_frequency_axis_in_wavenumbers():
    nu, _ = vdos(np.zeros((1000, 1, 3)), np.ones(1), 0.002)  # zero-padded: same Nyquist
    # Nyquist of 2 fs frames: 1/(2·0.002 ps) = 250 ps⁻¹ = 8339.1 cm⁻¹
    assert abs(nu[-1] - 250.0 / C_CM_PER_PS) < 1e-9
    assert abs(nu[-1] - 8339.1) < 0.1


def test_peak_position_is_the_parabola_vertex():
    nu = np.arange(0.0, 100.0, 1.0)
    s = -((nu - 42.3) ** 2) + 1000.0
    assert abs(peak_position(nu, s, 30, 60) - 42.3) < 1e-9


def test_classify_bound_free_mixed():
    mask = np.array([[True, False, True], [True, False, False]])
    assert classify(mask).tolist() == [1, 0, -1]
