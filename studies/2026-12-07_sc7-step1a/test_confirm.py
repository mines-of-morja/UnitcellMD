"""Tests of confirm.py (SC-7 three-seed confirmation; rule in README "Confirmation")."""

import json
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))

import confirm
from analyze import DH_TARGET, DH_TOL, T_K, dh_vap


def test_verdict_bands_are_inclusive():
    assert confirm.verdict(0.003, DH_TARGET + DH_TOL, DH_TARGET, DH_TOL)["accepted"]
    assert confirm.verdict(-0.003, DH_TARGET - DH_TOL, DH_TARGET, DH_TOL)["accepted"]


def test_verdict_fails_on_either_target():
    v = confirm.verdict(0.0031, DH_TARGET, DH_TARGET, DH_TOL)
    assert not v["rho_ok"] and v["dh_vap_ok"] and not v["accepted"]
    v = confirm.verdict(0.0, DH_TARGET + 1.01, DH_TARGET, DH_TOL)
    assert v["rho_ok"] and not v["dh_vap_ok"] and not v["accepted"]


def test_combine_means_over_liquid_seeds():
    seeds = [
        {"rho_g_cm3": 1.00, "u_liq_per_molecule_kjmol": -60.0},
        {"rho_g_cm3": 1.01, "u_liq_per_molecule_kjmol": -61.0},
        {"rho_g_cm3": 1.02, "u_liq_per_molecule_kjmol": -62.0},
    ]
    gas = [-25.0, -25.2, -24.8]
    r = confirm.combine(seeds, gas, T_K)
    assert r["rho_g_cm3"] == pytest.approx(1.01)
    assert r["rho_se_g_cm3"] == pytest.approx(0.01 / 3**0.5)
    assert r["dh_vap_kjmol"] == pytest.approx(dh_vap(-25.0, -61.0, T_K))
    assert r["dh_vap_per_seed_kjmol"][0] == pytest.approx(dh_vap(-25.0, -60.0, T_K))
    assert r["dh_vap_se_kjmol"] > 1.0 / 3**0.5  # gas spread adds in quadrature


def test_make_without_candidate_makes_nothing(tmp_path, monkeypatch):
    solve = tmp_path / "solve.json"
    solve.write_text(json.dumps({"candidate": False, "reason": "outside the map"}))
    out = tmp_path / "confirm.json"
    monkeypatch.setattr(confirm, "SOLVE", solve)
    monkeypatch.setattr(confirm, "OUT", out)
    monkeypatch.setattr(confirm, "CONFIRM", tmp_path / "liq")
    assert confirm.make() == 0
    d = json.loads(out.read_text())
    assert d["made"] is False and "outside the map" in d["reason"]
    assert not (tmp_path / "liq").exists()


def test_analyze_without_packages_reports_the_reason(tmp_path, monkeypatch, capsys):
    out = tmp_path / "confirm.json"
    out.write_text(json.dumps({"made": False, "reason": "solve gave no candidate"}))
    monkeypatch.setattr(confirm, "OUT", out)
    assert confirm.analyze() == 0
    assert "no candidate" in capsys.readouterr().out
