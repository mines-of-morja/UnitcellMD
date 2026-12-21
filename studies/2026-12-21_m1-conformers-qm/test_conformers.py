"""Tests of conformers.py against cases with known answers (oracle venv)."""

import sys
from pathlib import Path

import numpy as np
import openmm as mm
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))
import conformers as c


@pytest.mark.parametrize("phi", [0.0, 60.0, 179.0, -75.0])
def test_dihedral_of_a_built_geometry(phi: float) -> None:
    a = np.radians(phi)
    p = np.array([[1.0, 0, 0], [0, 0, 0], [0, 0, 1], [np.cos(a), np.sin(a), 1]])
    assert c.dihedral_deg(p, 0, 1, 2, 3) == pytest.approx(phi, abs=1e-9)


def test_angle_change_wraps() -> None:
    assert c.angle_change(179.0, -179.0) == pytest.approx(2.0)
    assert c.angle_change(-60.0, 60.0) == pytest.approx(120.0)


def test_heavy_torsions_skip_hydrogen() -> None:
    bonds = [(0, 1), (1, 2), (2, 3), (3, 4)]
    assert c.heavy_torsions(bonds, ["C", "C", "O", "C", "H"]) == [(0, 1, 2, 3)]


def test_minimize_a_stretched_bond() -> None:
    s = mm.System()
    s.addParticle(12.0)
    s.addParticle(12.0)
    f = mm.HarmonicBondForce()
    f.addBond(0, 1, 0.15, 1000.0)
    s.addForce(f)
    e0, e1, pos = c.minimize(s, np.array([[0.0, 0, 0], [0.17, 0, 0]]))
    assert e0 == pytest.approx(0.5 * 1000 * 0.02**2)
    assert e1 == pytest.approx(0.0, abs=1e-9)
    assert np.linalg.norm(pos[1] - pos[0]) == pytest.approx(0.15, abs=1e-6)


def test_hartree_in_kjmol() -> None:
    assert c.HARTREE_KJMOL == pytest.approx(2625.4996, abs=1e-3)
