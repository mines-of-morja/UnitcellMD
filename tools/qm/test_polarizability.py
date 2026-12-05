"""polarizability.py pure functions: finite differences, model file, topology (no Psi4).

python -m pytest tools/qm/test_polarizability.py
"""

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))
import polarizability as pol


def _analytic(n_atoms, seed=0):
    """alpha(x) = A + B·x + ½ xᵀQx + (1/6) xᵀxᵀCx, all tensors symmetric in the (3, 3) part.

    Quadratic terms cancel exactly in central differences; the cubic term is the leading
    O(h²) error.
    """
    rng = np.random.default_rng(seed)
    n3 = 3 * n_atoms

    def sym(t):
        return 0.5 * (t + np.swapaxes(t, -1, -2))

    a = sym(rng.normal(size=(3, 3)))
    b = sym(rng.normal(size=(n3, 3, 3)))
    q = sym(rng.normal(size=(n3, n3, 3, 3)))
    c = sym(rng.normal(size=(n3, n3, n3, 3, 3)))

    def alpha(x):
        return (a + np.einsum("kij,k->ij", b, x)
                + 0.5 * np.einsum("klij,k,l->ij", q, x, x)
                + np.einsum("klmij,k,l,m->ij", c, x, x, x) / 6.0)  # fmt: skip

    return n3, b, alpha


def _fd_error(n3, alpha, b, step_bohr):
    a_plus = np.empty((n3, 3, 3))
    a_minus = np.empty((n3, 3, 3))
    for k in range(n3):
        x = np.zeros(n3)
        x[k] = step_bohr
        a_plus[k], a_minus[k] = alpha(x), alpha(-x)
    d = pol.assemble_derivative(a_plus, a_minus, step_bohr)
    return float(np.max(np.abs(d - b)))


def test_derivative_recovers_linear_part_to_second_order():
    n3, b, alpha = _analytic(2)
    e1 = _fd_error(n3, alpha, b, 0.01)
    e2 = _fd_error(n3, alpha, b, 0.005)
    assert e1 > 0.0  # the cubic term drives the error
    assert 3.6 < e1 / e2 < 4.4  # central differences: O(h²), error quarters when h halves
    assert e2 < 5e-5


def test_displacements_count_and_offsets():
    rng = np.random.default_rng(1)
    xyz = rng.normal(size=(4, 3))
    base = xyz.copy()
    step = 0.005
    disp = pol.displacements(xyz, step)
    assert len(disp) == 6 * 4
    for idx, (atom, axis, sign, geom) in enumerate(disp):
        assert (atom, axis, sign) == (idx // 6, (idx // 2) % 3, 1.0 - 2.0 * (idx % 2))
        want = base.copy()
        want[atom, axis] += sign * step
        np.testing.assert_array_equal(geom, want)
    np.testing.assert_array_equal(xyz, base)  # input not mutated


def test_assemble_derivative_shape_checks():
    with pytest.raises(ValueError, match="3N"):
        pol.assemble_derivative(np.zeros((4, 3, 3)), np.zeros((4, 3, 3)), 0.01)
    with pytest.raises(ValueError, match="differ"):
        pol.assemble_derivative(np.zeros((6, 3, 3)), np.zeros((6, 3, 2)), 0.01)
    with pytest.raises(ValueError, match="positive"):
        pol.assemble_derivative(np.zeros((6, 3, 3)), np.zeros((6, 3, 3)), 0.0)


def test_symmetrize_and_check():
    rng = np.random.default_rng(3)
    t = rng.normal(size=(6, 3, 3))
    s = pol.symmetrize(t)
    assert pol.check_symmetric(s) == pytest.approx(0.0, abs=1e-15)
    assert pol.check_symmetric(t) > 0.1
    with pytest.raises(ValueError, match="asymmetry"):
        pol.check_symmetric(t, tol=1e-9)


def test_isotropic_mean():
    assert pol.isotropic_mean(np.diag([3.0, 6.0, 9.0])) == pytest.approx(6.0)


def _model_kwargs():
    rng = np.random.default_rng(2)
    n = 3
    return {
        "molecule_type": "EC",
        "elements": ["C", "O", "H"],
        "xyz_ref_nm": rng.normal(size=(n, 3)),
        "masses_amu": [12.011, 15.999, 1.008],
        "alpha0_au": pol.symmetrize(rng.normal(size=(3, 3))),
        "dalpha_dx_au": pol.symmetrize(rng.normal(size=(3 * n, 3, 3))),
        "qm_method": "wb97x-d",
        "qm_basis": "aug-cc-pvdz",
        "qm_code": "psi4 1.9.1",
        "qm_frozen_core": True,
        "fd_step_angstrom": 0.005,
        "inputs_sha256": pol.sha256_inputs(
            "3\n\nC 0 0 0\nO 1 0 0\nH 0 1 0\n", "wb97x-d", "aug-cc-pvdz", 0.005
        ),
    }


def test_model_round_trip_and_checksum(tmp_path):
    kw = _model_kwargs()
    path = tmp_path / "EC.npz"
    pol.write_model(path, **kw)
    m = pol.read_model(path)
    assert m["format"] == "ucmd-raman-model"
    assert m["format_version"] == 1
    assert m["molecule_type"] == "EC"
    assert m["elements"] == kw["elements"]
    assert m["units"] == {"alpha": "a0^3", "dalpha_dx": "a0^2", "xyz": "nm"}
    for key in ("xyz_ref_nm", "masses_amu", "alpha0_au", "dalpha_dx_au"):
        np.testing.assert_array_equal(m[key], kw[key])
    assert m["qm_method"] == "wb97x-d"
    assert m["qm_basis"] == "aug-cc-pvdz"
    assert m["qm_code"] == "psi4 1.9.1"
    assert m["qm_frozen_core"] is True
    assert m["fd_step_angstrom"] == 0.005
    assert m["fd_scheme"] == "central"
    assert m["sha256_inputs"] == kw["inputs_sha256"]
    # the checksum is deterministic and changes with any input
    again = pol.sha256_inputs("3\n\nC 0 0 0\nO 1 0 0\nH 0 1 0\n", "wb97x-d", "aug-cc-pvdz", 0.005)
    assert again == kw["inputs_sha256"]
    assert pol.sha256_inputs("x", "m", "b", 0.005) != pol.sha256_inputs("x", "m", "b", 0.0025)


def test_read_model_refuses_other_formats(tmp_path):
    path = tmp_path / "other.npz"
    np.savez(path, format="something-else", format_version=1)
    with pytest.raises(ValueError, match="not a ucmd-raman-model"):
        pol.read_model(path)


def test_topology_mismatch_refused(tmp_path):
    path = tmp_path / "EC.npz"
    pol.write_model(path, **_model_kwargs())
    m = pol.read_model(path)
    pol.check_topology(m, ["C", "O", "H"])  # matching order passes
    with pytest.raises(ValueError, match="EC.*position 1.*model has O.*system has H"):
        pol.check_topology(m, ["C", "H", "O"])
    with pytest.raises(ValueError, match="atom count"):
        pol.check_topology(m, ["C", "O"])
