"""Tests of analyze.py on small synthetic input (run with the ucmd-analysis interpreter)."""

import importlib.util
import json
from pathlib import Path

import numpy as np
import pytest
from ucmd_analysis import constants as c
from ucmd_analysis.stefan_maxwell import onsager_from_stefan_maxwell

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("a1_analyze", HERE / "analyze.py")
analyze = importlib.util.module_from_spec(spec)
spec.loader.exec_module(analyze)


def test_reading_uses_the_words_of_the_design():
    assert analyze.reading(1.00, 0.01, 0.15) == "inside"
    assert analyze.reading(0.48, 0.09, 0.15) == "outside"
    assert analyze.reading(1.09, 0.22, 0.15) == "undecided at 2 sigma"
    assert analyze.reading(0.63, 0.14, 0.15) == "undecided at 2 sigma"  # outside, but 2 SE reach the edge


def test_measured_values_come_from_the_ledger():
    assert analyze.measured("25") == {"rho_g_cm3": 1.22916, "eta_mPa_s": 2.83145, "sigma_mS_cm": 11.0876}


def test_activation_energy_of_an_exact_arrhenius_law():
    gas = c.BOLTZMANN_KJMOL_PER_K
    y = [5.0 * np.exp(20.0 / (gas * analyze.POINTS[t][0])) for t in analyze.ARRHENIUS]
    assert analyze.activation(y)[0] == pytest.approx(20.0, rel=1e-9)
    assert analyze.activation(y, [0.1 * v for v in y])[0] == pytest.approx(20.0, rel=1e-9)


def test_fit_like_is_the_fit_of_v1():
    rng = np.random.default_rng(1)
    lags = np.arange(4001) * 0.03
    clean = 1.0 * (1 - np.exp(-lags / 0.6)) + 6.0 * (1 - np.exp(-lags / 12.0))
    noise = np.cumsum(rng.normal(0, 0.02, (8, len(lags))), axis=1)
    curves = clean + noise
    tdm = analyze.v1.tdm(curves, lags, n_boot=2)
    assert analyze.fit_like(tdm, curves, lags) == pytest.approx(tdm["eta_mPa_s"], rel=1e-12)
    assert tdm["eta_mPa_s"] == pytest.approx(7.0, rel=0.15)


def test_friction_recovers_known_diffusivities():
    names, masses = ["Li", "PF6", "solvent"], np.array([6.941, 144.962, 93.0])
    counts = {"Li": 44, "PF6": 44, "EC": 180, "DMC": 166, "EMC": 154, "VC": 9}
    n = np.array([44, 44, 509], dtype=float)
    volume, kt = 73.3, c.BOLTZMANN_J_PER_K * 298.15
    d = np.array([[np.nan, 3e-10, 0.6e-10], [3e-10, np.nan, 0.9e-10], [0.6e-10, 0.9e-10, np.nan]])
    lmat = onsager_from_stefan_maxwell(d, n / (volume * c.NM_IN_M**3), masses, kt)
    meta = {"species": names, "masses_amu": masses.tolist(), "merged": {"solvent": ["EC", "DMC", "EMC", "VC"]}}
    runs = []
    for scale in (0.99, 1.0, 1.01):
        doc = {f"L_{names[i]}_{names[j]}": {"mean": scale * lmat[i, j]} for i in range(3) for j in range(i, 3)}
        runs.append({"sm3": doc | {"_meta": meta}, "counts": counts, "volume_nm3": volume})
    out = analyze.friction(runs, "sm3", 298.15)
    assert out["Li-PF6"]["D_1e-10_m2_s"] == pytest.approx(3.0, rel=1e-6)
    assert out["Li-solvent"]["D_1e-10_m2_s"] == pytest.approx(0.6, rel=1e-6)
    assert out["PF6-solvent"]["inv_D_1e9_s_m2"] == pytest.approx(1 / 0.9 * 10, rel=1e-6)
    assert all(p["resolved"] for p in out.values())


def test_committed_result_applies_the_rules():
    doc = json.loads((HERE / "result" / "result.json").read_text())
    for t, p in doc["points"].items():
        assert p["transport_reported"] == all(p["beta"][s]["mean"] >= 0.9 for s in ("Li", "PF6")), t
        assert ("G4_sigma" in p["bands_shown_only"]) == p["transport_reported"], t
        assert p["eta"]["lower_bound"] == (p["eta"]["tau2_ps"] >= 0.999 * p["eta"]["t_cut_ps"]), t
        assert all(x["ok"] for x in p["T_com_nvt"]), t
        left_out = {x["run"] for x in p["eta"]["excluded_runs"]}
        assert left_out == {x["run"] for x in p["eta"]["T_com"] if not x["ok"]}, t
    prov = doc["provenance"]
    assert not prov["uncommitted_changes"] and not prov["ucmd_analysis_uncommitted_changes"]
    text = json.dumps(doc)
    assert "/home/" not in text and "/media/" not in text
