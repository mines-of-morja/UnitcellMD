"""dimers.py pure functions: uniform rotations, scan generation, rejection (no Psi4).

python -m pytest tools/qm/test_dimers.py
"""

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))
import dimers

# two small rigid monomers with project elements
MOL_A = [("C", 0.0, 0.0, 0.0), ("O", 1.2, 0.0, 0.0), ("H", -1.0, 0.8, 0.0)]
MOL_B = [("O", 0.0, 0.0, 0.0), ("H", 0.96, 0.0, 0.0), ("H", -0.24, 0.93, 0.0)]


def _coords(rows):
    return np.array([[x, y, z] for _, x, y, z in rows], dtype=float)


def _elements(rows):
    return [el for el, *_ in rows]


def _internal_distances(xyz):
    x = np.asarray(xyz, dtype=float)
    d = np.linalg.norm(x[:, None, :] - x[None, :, :], axis=2)
    return np.sort(d[np.triu_indices(len(x), 1)])


def test_uniform_rotations_are_rotations():
    """(a) Columns orthonormal, determinant +1: proper rotations."""
    rng = np.random.default_rng(0)
    r = dimers.uniform_rotations(50, rng)
    for m in r:
        np.testing.assert_allclose(m @ m.T, np.eye(3), atol=1e-12)
        assert np.linalg.det(m) == pytest.approx(1.0, abs=1e-12)


def test_scan_count_and_geometry_structure():
    """(b) At safe distances nothing is rejected: n_orient x n_dist geometries; monomer A
    sits with its COM at the origin, B at the requested COM-COM distance; the monomers stay
    rigid (internal distances unchanged by the rotations)."""
    distances = [6.0, 7.0, 8.0, 9.0]
    out = dimers.dimer_scan(MOL_A, MOL_B, n_orient=3, distances_ang=distances, seed=42)
    assert len(out["geometries"]) == 3 * 4
    assert out["n_requested"] == 12
    assert out["n_rejected"] == 0
    ref_a = _internal_distances(_coords(MOL_A))
    ref_b = _internal_distances(_coords(MOL_B))
    for g in out["geometries"]:
        xa, xb = _coords(g["xyz_a"]), _coords(g["xyz_b"])
        np.testing.assert_allclose(
            dimers.center_of_mass(xa, _elements(g["xyz_a"])), np.zeros(3), atol=1e-12
        )
        com_b = dimers.center_of_mass(xb, _elements(g["xyz_b"]))
        assert np.linalg.norm(com_b) == pytest.approx(g["distance_ang"], abs=1e-10)
        np.testing.assert_allclose(_internal_distances(xa), ref_a, atol=1e-10)
        np.testing.assert_allclose(_internal_distances(xb), ref_b, atol=1e-10)
        assert g["min_distance_ang"] == pytest.approx(dimers.min_interatomic(xa, xb), abs=1e-6)


def test_scan_reproducible_with_seed():
    """(c) The same seed reproduces the scan bitwise; a different seed does not."""
    kw = {"n_orient": 4, "distances_ang": [5.0, 6.0, 7.0]}
    one = dimers.dimer_scan(MOL_A, MOL_B, seed=7, **kw)
    two = dimers.dimer_scan(MOL_A, MOL_B, seed=7, **kw)
    three = dimers.dimer_scan(MOL_A, MOL_B, seed=8, **kw)
    assert one["geometries"] == two["geometries"]
    assert one["geometries"] != three["geometries"]


def test_min_contact_rejection():
    """(d) With a strict contact scale and close distances some geometries are rejected; the
    accepted ones all satisfy min d_ij >= scale x (r_vdw,i + r_vdw,j)."""
    scale = 0.95
    out = dimers.dimer_scan(
        MOL_A, MOL_B, n_orient=6, distances_ang=[3.0, 4.0, 5.0], seed=3,
        min_contact_scale=scale,
    )
    assert out["n_rejected"] > 0
    assert len(out["geometries"]) + out["n_rejected"] == out["n_requested"]
    assert len(out["geometries"]) > 0
    for g in out["geometries"]:
        xa, xb = _coords(g["xyz_a"]), _coords(g["xyz_b"])
        ra = np.array([dimers.VDW_RADII_ANG[e] for e in _elements(g["xyz_a"])])
        rb = np.array([dimers.VDW_RADII_ANG[e] for e in _elements(g["xyz_b"])])
        d = np.linalg.norm(xa[:, None, :] - xb[None, :, :], axis=2)
        assert np.all(d >= scale * (ra[:, None] + rb[None, :]))


def test_scan_validates_input():
    """(e) Bad settings and unknown elements raise instead of running."""
    with pytest.raises(ValueError):
        dimers.dimer_scan(MOL_A, MOL_B, n_orient=0, distances_ang=[5.0], seed=1)
    with pytest.raises(ValueError):
        dimers.dimer_scan(MOL_A, MOL_B, n_orient=1, distances_ang=[-5.0], seed=1)
    with pytest.raises(ValueError):
        dimers.dimer_scan([("Xx", 0.0, 0.0, 0.0)], MOL_B, n_orient=1,
                          distances_ang=[5.0], seed=1)
