"""Checks of tests.py: a known shift is found again, and tests.json is what the script writes."""

import json
import sys
from pathlib import Path

import pytest

pytest.importorskip("scipy")
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import tests as step3


def curve(t):
    return step3.vft(t, -2.2, 495.0, 145.0)


def test_shift_finds_a_liquid_that_is_31_K_too_cold():
    s, ds = step3.shift_with_error(np.exp(curve(298.15 - 31.0)), 0.1, curve, 298.15)
    assert s == pytest.approx(-31.0, abs=1e-6)
    assert ds > 0


def test_constant_fit_sees_a_growing_factor():
    assert step3.constant_fit([1.0, 1.0, 1.0], [0.1, 0.1, 0.1])["chi2"] == pytest.approx(0)
    assert step3.constant_fit([0.8, 1.0, 1.5], [0.1, 0.1, 0.1])["chi2"] > 20


def test_stored_result_is_current(tmp_path, monkeypatch, capsys):
    stored = json.loads((step3.HERE / "tests.json").read_text())
    monkeypatch.setattr(step3, "HERE", tmp_path)
    step3.main()
    new = json.loads((tmp_path / "tests.json").read_text())
    assert new["order_EC_over_DMC"] == stored["order_EC_over_DMC"]
    for key in ("constant_factor", "constant_shift_K", "constant_lambda"):
        assert new[key] == pytest.approx(stored[key], rel=1e-6)


def test_two_state_estimate_inverts_itself():
    import claims

    assert claims.free(0.7 * 2.0 + 0.3 * 0.5, 0.3, 0.5) == pytest.approx(2.0)


def test_dmc_models_reproduce_cohesion_step_0():
    m = json.loads((step3.HERE / "dmc_models.json").read_text())["models"]
    assert m["M1"]["u_kJ_mol"]["lj"][0] == pytest.approx(-32.34, abs=0.3)
    assert m["M1"]["u_kJ_mol"]["coulomb"][0] == pytest.approx(-16.71, abs=0.3)
    for row in m.values():
        q = {k: v[2] for k, v in row["atoms"].items()}
        assert q["C"] + q["Oc"] + 2 * q["Oe"] + 2 * q["Me"] + 6 * q["H"] == pytest.approx(
            0, abs=2e-3
        )
