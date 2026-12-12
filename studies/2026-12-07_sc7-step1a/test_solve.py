"""Tests of the SC-7 solve and of analyze_point: analytic and synthetic cases only (no run output needed).

ucmd-analysis/.venv/bin/python -m pytest studies/2026-12-07_sc7-step1a/test_solve.py
"""

from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))

import analyze as a
import solve as s

RHO_T = 1.00688


def rho_lin(e, g):  # a plane with the expected signs: rho rises with s_eps, falls with s_sigma
    return 1.0346 + 0.12 * (e - 1.0) - 3.1 * (g - 1.0)


def dh_lin(e, g):
    return 54.6 + 50.0 * (e - 1.0) - 20.0 * (g - 1.0)


def point(e, g, f_rho=rho_lin, f_dh=dh_lin, se_rho=1e-4, se_dh=0.05):
    return {
        "s_eps": e,
        "s_sigma": g,
        "rho_g_cm3": f_rho(e, g),
        "rho_se_g_cm3": se_rho,
        "dh_vap_kjmol": f_dh(e, g),
        "dh_vap_se_kjmol": se_dh,
    }


def test_exact_plane_is_solved_exactly():
    pts = [point(e, 1.0) for e in (1.0, 0.85, 0.70)]
    p1b = point(0.71, 0.98)
    r = s.solve(pts, p1b, RHO_T)
    assert rho_lin(r["s_eps_unrounded"], r["s_sigma_unrounded"]) == pytest.approx(RHO_T, abs=1e-12)
    assert dh_lin(r["s_eps_unrounded"], r["s_sigma_unrounded"]) == pytest.approx(40.5, abs=1e-10)
    assert r["jacobian"]["drho_ds_sigma"] == pytest.approx(-3.1)
    assert r["jacobian"]["ddh_ds_eps"] == pytest.approx(50.0)
    assert r["candidate"] is True
    assert r["s_eps"] == round(r["s_eps_unrounded"], 3)


def test_mc_spread_scales_with_the_errors():
    pts = [point(e, 1.0) for e in (1.0, 0.85, 0.70)]
    r1 = s.solve(pts, point(0.71, 0.98), RHO_T)
    pts2 = [point(e, 1.0, se_rho=2e-4, se_dh=0.1) for e in (1.0, 0.85, 0.70)]
    r2 = s.solve(pts2, point(0.71, 0.98, se_rho=2e-4, se_dh=0.1), RHO_T)
    assert r1["mc"]["used"] == s.N_MC
    assert r2["s_sigma_sd"] / r1["s_sigma_sd"] == pytest.approx(2.0, rel=0.1)
    assert s.solve(pts, point(0.71, 0.98), RHO_T) == r1  # fixed seed: reproducible


def test_solution_outside_the_sigma_range_is_not_a_candidate():
    # this plane needs s_sigma > 1.00 for the density target
    def rho_low(e, g):
        return 0.97 + 0.12 * (e - 1.0) - 3.1 * (g - 1.0)

    pts = [point(e, 1.0, f_rho=rho_low) for e in (1.0, 0.85, 0.70)]
    r = s.solve(pts, point(0.71, 0.98, f_rho=rho_low), RHO_T)
    assert r["s_sigma_unrounded"] < 0.98 or r["s_sigma_unrounded"] > 1.0
    assert r["candidate"] is False
    assert "next map point" in r["reason"]


def test_singular_jacobian_stops():
    def rho_flat_sigma(e, g):
        return 1.0346 + 0.12 * (e - 1.0)

    def dh_flat_sigma(e, g):
        return 54.6 + 50.0 * (e - 1.0)

    pts = [point(e, 1.0, rho_flat_sigma, dh_flat_sigma) for e in (1.0, 0.85, 0.70)]
    r = s.solve(pts, point(0.71, 0.98, rho_flat_sigma, dh_flat_sigma), RHO_T)
    assert r["candidate"] is False and "singular" in r["reason"]


def test_step1b_outside_step1a_range_is_an_error():
    pts = [point(e, 1.0) for e in (1.0, 0.85, 0.70)]
    with pytest.raises(ValueError):
        s.solve(pts, point(0.65, 0.98), RHO_T)


def write_thermo(path: Path, rows: list[tuple[float, ...]], cols: tuple[str, ...]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    lines = ["# " + "\t".join(("step", "time_ps", *cols))]
    lines += ["\t".join(str(v) for v in (round(t * 1000), t, *r)) for t, *r in rows]
    path.write_text("\n".join(lines) + "\n")


def test_analyze_point_on_synthetic_files(tmp_path):
    liq, gas = tmp_path / "liq", tmp_path / "gas"
    pkg = liq / "packages/emc_x.ucsys"
    pkg.mkdir(parents=True)
    doc = {
        "components": [{"molecule_type": "EMC", "count": 2}],
        "molecule_types": {"EMC": {"atoms": [{"mass_amu": 50.0}, {"mass_amu": 54.0}]}},
    }
    (pkg / "system.json").write_text(json.dumps(doc))
    # liquid: constant V and U after 500 ps (rows every 100 ps up to 2000 ps)
    rows = [(t, -120.0, 0.5) for t in range(100, 2001, 100)]
    write_thermo(liq / "runs/emc_x/T25C/out/thermo.tsv", rows, ("potential_kjmol", "volume_nm3"))
    for k, u in zip(a.SEEDS, (-9.0, -10.0, -11.0), strict=True):
        g_rows = [(t, u) for t in range(500, 10001, 500)]
        write_thermo(gas / f"runs/gas_x_s{k}/T25C/out/thermo.tsv", g_rows, ("potential_kjmol",))
    p = a.analyze_point("x", 0.8, 0.99, liq, gas, 1.0)
    rho = 2 * 104.0 * a.AMU_IN_G / (0.5 * a.CM3_PER_NM3)
    assert p["rho_g_cm3"] == pytest.approx(rho)
    assert p["rho_se_g_cm3"] == 0.0
    assert p["dh_vap_kjmol"] == pytest.approx(a.dh_vap(-10.0, -60.0, a.T_K))
    assert p["dh_vap_se_kjmol"] == pytest.approx(1.0 / math.sqrt(3))
    assert (p["s_eps"], p["s_sigma"]) == (0.8, 0.99)
