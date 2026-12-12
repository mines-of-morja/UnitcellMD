"""lj_fit.py: Coulomb hand value, LJ model, synthetic parameter recovery (no Psi4).

python -m pytest tools/qm/test_lj_fit.py
"""

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))
import dimers
import lj_fit

# true parameters: type -> (sigma Å, epsilon kcal/mol); shared type Tb couples the families
TRUE = {"Ta": (3.4, 0.20), "Tb": (3.0, 0.15), "Tc": (3.6, 0.25)}
MOL_A = [("C", 0.0, 0.0, 0.0), ("O", 1.3, 0.4, 0.0), ("O", -0.6, -1.0, 0.5)]
MOL_A_TYPES = ["Ta", "Tb", "Tb"]
MOL_A_Q = [0.4, -0.2, -0.2]
MOL_B = [("O", 0.0, 0.0, 0.0), ("C", 1.1, -0.5, 0.3), ("C", -0.5, 0.9, -0.4)]
MOL_B_TYPES = ["Tb", "Tc", "Tc"]
MOL_B_Q = [0.3, -0.15, -0.15]


def make_samples(noise=0.0):
    """Dimer samples whose QM energies are exactly LJ(TRUE) + Coulomb (+ noise)."""
    samples = []
    cases = [
        ("AA", 11, MOL_A, MOL_A_TYPES, MOL_A_Q, MOL_A, MOL_A_TYPES, MOL_A_Q),
        ("BB", 12, MOL_B, MOL_B_TYPES, MOL_B_Q, MOL_B, MOL_B_TYPES, MOL_B_Q),
        ("AB", 13, MOL_A, MOL_A_TYPES, MOL_A_Q, MOL_B, MOL_B_TYPES, MOL_B_Q),
    ]
    for fam, seed, ma, ta, qa, mb, tb, qb in cases:
        scan = dimers.dimer_scan(
            ma, mb, n_orient=4, distances_ang=list(np.arange(3.4, 6.41, 0.4)), seed=seed,
            min_contact_scale=0.5,
        )
        rng = np.random.default_rng(seed + 100)
        for g in scan["geometries"]:
            xa = np.array([[x, y, z] for _, x, y, z in g["xyz_a"]])
            xb = np.array([[x, y, z] for _, x, y, z in g["xyz_b"]])
            e = lj_fit.lj_energy_kcal(xa, xb, ta, tb, TRUE)
            e += lj_fit.coulomb_energy_kcal(xa, xb, qa, qb)
            e += noise * rng.standard_normal()
            samples.append(
                {"family": fam, "xyz_a": xa, "xyz_b": xb, "types_a": ta, "types_b": tb,
                 "q_a": qa, "q_b": qb, "e_qm_kcal": e}
            )
    return samples


def test_coulomb_two_point_charges_hand_value():
    """(a) Two +1e charges at 1 Å: +332.0637 kcal/mol (k_e e^2 N_A, CODATA 2018)."""
    e = lj_fit.coulomb_energy_kcal([[0.0, 0.0, 0.0]], [[1.0, 0.0, 0.0]], [1.0], [1.0])
    assert e == pytest.approx(332.0637, rel=1e-5)
    # +0.5e and -1e at 2 Å: half the strength, half the charge product
    e2 = lj_fit.coulomb_energy_kcal([[0.0, 0.0, 0.0]], [[2.0, 0.0, 0.0]], [0.5], [-1.0])
    assert e2 == pytest.approx(-0.25 * 332.0637, rel=1e-5)
    # a.u. identity: 1 e pair at 1 bohr is exactly 1 hartree
    e3 = lj_fit.coulomb_energy_hartree(
        [[0.0, 0.0, 0.0]], [[lj_fit.ANGSTROM_PER_BOHR, 0.0, 0.0]], [1.0], [1.0]
    )
    assert e3 == pytest.approx(1.0, rel=1e-12)


def test_lj_energy_hand_value():
    """(b) One pair at r: 4 eps [(sig/r)^12 - (sig/r)^6]; unlike types mix geometrically."""
    e = lj_fit.lj_energy_kcal(
        [[0.0, 0.0, 0.0]], [[4.0, 0.0, 0.0]], ["Ta"], ["Ta"], {"Ta": (4.0, 0.5)}
    )
    assert e == pytest.approx(4 * 0.5 * (1.0 - 1.0) + 4 * 0.5 * (1.0 - 1.0))  # r == sigma: 0
    e = lj_fit.lj_energy_kcal(
        [[0.0, 0.0, 0.0]], [[2.0 ** (1 / 6) * 4.0, 0.0, 0.0]], ["Ta"], ["Ta"],
        {"Ta": (4.0, 0.5)},
    )
    assert e == pytest.approx(-0.5, rel=1e-12)  # minimum at r = 2^(1/6) sigma: -epsilon
    e = lj_fit.lj_energy_kcal(
        [[0.0, 0.0, 0.0]], [[4.0, 0.0, 0.0]], ["Ta"], ["Tb"],
        {"Ta": (4.0, 0.25), "Tb": (9.0, 0.81)},
    )
    sig, eps = np.sqrt(4.0 * 9.0), np.sqrt(0.25 * 0.81)  # geometric mixing
    assert e == pytest.approx(4 * eps * ((sig / 4.0) ** 12 - (sig / 4.0) ** 6), rel=1e-12)


def test_repulsion_weights():
    """(c) w = min(1, exp(-E/kT_w)): bound points keep 1, repulsive decay exponentially."""
    w = lj_fit.repulsion_weights([-5.0, 0.0, 5.0, 50.0], 5.0)
    assert w[0] == 1.0 and w[1] == 1.0
    assert w[2] == pytest.approx(np.exp(-1.0), rel=1e-12)
    assert w[3] == pytest.approx(np.exp(-10.0), rel=1e-12)
    assert np.all(np.diff(w) <= 0)
    with pytest.raises(ValueError):
        lj_fit.repulsion_weights([1.0], 0.0)


def test_fit_recovers_true_parameters():
    """(d) Synthetic energies from known (sigma, epsilon) + Coulomb are recovered:
    sigma to 1e-4 Å, epsilon to 1e-4 relative, RMSE ~ 0."""
    samples = make_samples()
    initial = {t: (s * 1.15, e * 0.8) for t, (s, e) in TRUE.items()}
    res = lj_fit.fit_lj(samples, initial=initial)
    for t, (s0, e0) in TRUE.items():
        p = res["parameters"][t]
        assert not p["fixed"]
        assert abs(p["sigma_ang"] - s0) < 1e-4
        assert abs(p["epsilon_kcal_mol"] / e0 - 1.0) < 1e-4
        assert p["sigma_err_ang"] >= 0.0 and p["epsilon_err_kcal_mol"] >= 0.0
    assert res["rmse_kcal_mol"] < 1e-8
    assert set(res["rmse_by_family_kcal_mol"]) == {"AA", "BB", "AB"}
    for v in res["rmse_by_family_kcal_mol"].values():
        assert v < 1e-8


def test_fit_with_fixed_types():
    """(e) A type held at its true value stays there; the others are still recovered."""
    samples = make_samples()
    initial = {"Tb": (3.3, 0.12), "Tc": (3.2, 0.30)}
    res = lj_fit.fit_lj(samples, initial=initial, fixed_types={"Ta": TRUE["Ta"]})
    p = res["parameters"]
    assert p["Ta"]["fixed"]
    assert p["Ta"]["sigma_ang"] == TRUE["Ta"][0]
    assert p["Ta"]["epsilon_kcal_mol"] == TRUE["Ta"][1]
    for t in ("Tb", "Tc"):
        s0, e0 = TRUE[t]
        assert abs(p[t]["sigma_ang"] - s0) < 1e-4
        assert abs(p[t]["epsilon_kcal_mol"] / e0 - 1.0) < 1e-4
    assert res["n_fixed_types"] == 1
    assert res["n_free_params"] == 4


def test_uncertainties_from_jacobian_with_noise():
    """(f) With noisy targets the Jacobian uncertainties are positive and the fit still lands
    within a few standard errors of the truth."""
    samples = make_samples(noise=2e-3)
    initial = {t: (s * 1.1, e * 0.9) for t, (s, e) in TRUE.items()}
    res = lj_fit.fit_lj(samples, initial=initial)
    for t, (s0, e0) in TRUE.items():
        p = res["parameters"][t]
        assert p["sigma_err_ang"] > 0.0
        assert p["epsilon_err_kcal_mol"] > 0.0
        assert abs(p["sigma_ang"] - s0) < 10.0 * p["sigma_err_ang"] + 1e-3
        assert abs(p["epsilon_kcal_mol"] - e0) < 10.0 * p["epsilon_err_kcal_mol"] + 1e-3


def test_fit_validates_input():
    """(g) Missing start values and non-positive parameters raise instead of fitting."""
    samples = make_samples()
    with pytest.raises(ValueError, match="start values"):
        lj_fit.fit_lj(samples, initial={"Ta": (3.4, 0.2), "Tb": (3.0, 0.15)})
    with pytest.raises(ValueError, match="positive"):
        lj_fit.fit_lj(samples, initial={"Ta": (-3.4, 0.2), "Tb": (3.0, 0.15),
                                        "Tc": (3.6, 0.25)})
    with pytest.raises(ValueError, match="underdetermined"):
        lj_fit.fit_lj(samples[:3], initial={t: TRUE[t] for t in TRUE})
