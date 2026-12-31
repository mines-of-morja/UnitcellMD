"""Analytic checks of modes.py (way A)."""

import numpy as np

from modes import (
    C_CM_S,
    COULOMB,
    MOLECULES,
    OMEGA2,
    gradient,
    hessian,
    modes,
    solve,
    terms,
)


def test_diatomic_carbonyl():
    """K = 570 kcal/mol/A^2 in the K(r - r0)^2 form: nu = sqrt(2K/mu)/(2 pi c)."""
    t = {"x": np.array([[0, 0, 0], [0, 0, 1.229]]), "m": np.array([12.011, 15.999]), "bonds": [(0, 1, 570.0, 1.229)], "angles": [],
             "torsions": [], "impropers": [], "nonb": []}  # fmt: skip
    mu = 12.011 * 15.999 / 28.010
    want = np.sqrt(2 * 570 * 418.4 / mu) * 1e12 / (2 * np.pi * C_CM_S)  # 418.4: kcal/mol/A^2 -> kJ/mol/nm^2
    nu, _ = modes(hessian(t["x"], t), t["m"], OMEGA2)
    assert abs(nu[-1] - want) < 1e-2 and abs(want - 1399.8) < 0.1


def test_pf6_breathing_mode():
    """A1g of an octahedron with harmonic bonds: only F moves, nu = sqrt(k/m_F)/(2 pi c); 3 rigid + 3 zero modes, triple degeneracies."""
    _, _, nu, v = solve("PF6")
    want = np.sqrt(310000.0 / 18.998) * 1e12 / (2 * np.pi * C_CM_S)
    p_at_rest = np.abs(v[:, :3]).max(axis=1) < 1e-6
    assert np.abs(nu[p_at_rest] - want).min() < 1e-2


def test_coulomb_constant_and_counts():
    assert abs(COULOMB - 332.0637) < 1e-3
    for name, (na, nt) in {"EC": (17, 19), "DMC": (17, 10), "EMC": (23, 19), "VC": (11, 12), "PF6": (12, 0)}.items():
        t = terms(MOLECULES[name])
        assert (len(t["angles"]), len(t["torsions"])) == (na, nt), name


def test_gradient_against_differences():
    t = terms(MOLECULES["EMC"])
    from modes import energy

    g = gradient(t["x"], t)
    for a in (0, 7, 20, 44):
        d = np.zeros(45)
        d[a] = 1e-5
        d = d.reshape(-1, 3)
        assert abs((energy(t["x"] + d, t) - energy(t["x"] - d, t)) / 2e-5 - g[a]) < 1e-5
