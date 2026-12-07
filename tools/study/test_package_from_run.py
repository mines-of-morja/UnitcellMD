"""Tests of package_from_run.py's density target (needs numpy, h5py and ucmd_analysis, e.g. the
ucmd-analysis venv; skipped elsewhere)."""

from __future__ import annotations

import sys
from pathlib import Path

import pytest

pytest.importorskip("h5py")
constants = pytest.importorskip("ucmd_analysis.constants")
sys.path.insert(0, str(Path(__file__).resolve().parent))
import package_from_run as pfr


def system() -> dict:
    return {
        "molecule_types": {
            "W": {"atoms": [{"mass_amu": 15.999}, {"mass_amu": 1.008}, {"mass_amu": 1.008}]},
            "Ar": {"atoms": [{"mass_amu": 39.948}]},
        },
        "components": [{"molecule_type": "W", "count": 10}, {"molecule_type": "Ar", "count": 3}],
    }


def test_total_mass():
    assert pfr.total_mass_amu(system()) == pytest.approx(10 * 18.015 + 3 * 39.948, rel=1e-12)


def test_volume_at_density_round_trip():
    mass = pfr.total_mass_amu(system())
    v = pfr.volume_at_density_nm3(mass, 1.1817)
    # density back from the volume: g / cm³ with 1 nm³ = 1e-21 cm³
    assert mass * constants.AMU_IN_G / (v * 1e-21) == pytest.approx(1.1817, rel=1e-12)
    # one water molecule at 1 g/cm³ takes about 0.0299 nm³
    one = {"molecule_types": system()["molecule_types"],
           "components": [{"molecule_type": "W", "count": 1}]}
    assert pfr.volume_at_density_nm3(pfr.total_mass_amu(one), 1.0) == pytest.approx(0.02991, abs=1e-5)
