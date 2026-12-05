"""Tests of li_lj_map.py (run with the oracle's venv).

The interpolation and the band summary are checked on synthetic maps with a known answer. With
FFCHECK_PACKAGES set to a directory made by build_packages.sh, the two cited corners are checked
against the "Li⁺ LJ alone" table of README.md (to 0.01 kcal/mol, acceptance of issue #25), and a
grid point at the package's own Li⁺ LJ against the package run.
"""

from __future__ import annotations

import json
import math
import os
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))
import li_binding_drude as ld
import li_lj_map as lm


def test_grid_is_the_issue_grid():
    assert lm.SIGMA_NM[0] == 0.12 and lm.SIGMA_NM[-1] == 0.30
    assert np.allclose(np.diff(lm.SIGMA_NM), 0.01)
    eps = np.array(lm.EPSILON_KJMOL)
    assert eps[0] == pytest.approx(0.002) and eps[-1] == pytest.approx(0.8)
    assert np.allclose(eps, np.geomspace(0.002, 0.8, len(eps)), rtol=5e-6, atol=0.0)  # 6 significant digits
    assert lm.Q_LI == (1.0, 0.75)


def test_crossing_linear():
    x = [0.0, 1.0, 2.0, 3.0]
    assert lm.crossing(x, [0.0, 2.0, 4.0, 6.0], 3.0) == pytest.approx(1.5)
    assert lm.crossing(x, [0.0, 2.0, 4.0, 6.0], 4.0) == pytest.approx(2.0)
    assert lm.crossing(x, [6.0, 4.0, 2.0, 0.0], 5.0) == pytest.approx(0.5)  # falling
    assert lm.crossing(x, [0.0, 2.0, 4.0, 6.0], 7.0) is None
    assert lm.crossing(x, [0.0, 2.0, 0.0, 2.0], 1.0) == pytest.approx(0.5)  # first crossing


def synthetic(q: float = 1.0) -> list[dict]:
    """Li–O = 0.1 + 0.3 σ + 0.002 ln(ε/0.01) for every solvent; E = −40 − 10 σ + offset."""
    offset = {"EC": -2.0, "EMC": 0.0, "DMC": 0.5}
    out = []
    for s, off in offset.items():
        for sigma in lm.SIGMA_NM:
            for eps in lm.EPSILON_KJMOL:
                out.append({
                    "solvent": s, "q_li_e": q, "sigma_nm": sigma, "epsilon_kjmol": eps,
                    "li_o_nm": 0.1 + 0.3 * sigma + 0.002 * math.log(eps / 0.01),
                    "e_bind_kcalmol": -40.0 - 10.0 * sigma + off,
                })
    return out


def test_band_on_a_linear_map():
    rows = lm.band(synthetic(), 1.0, target=0.176, half=0.002)
    assert len(rows) == len(lm.EPSILON_KJMOL)
    for r in rows:
        shift = 0.002 * math.log(r["epsilon_kjmol"] / 0.01)
        want = (0.076 - shift) / 0.3
        if not lm.SIGMA_NM[0] <= want <= lm.SIGMA_NM[-1]:
            assert r["sigma_at_target_nm"] is None
            continue
        assert r["sigma_at_target_nm"] == pytest.approx(want, abs=1e-12)
        for s in ("EC", "EMC", "DMC"):
            band = r["sigma_nm"][s]
            assert band["monotonic"]
            assert band["target"] == pytest.approx(want, abs=1e-12)
            if band["low"] is not None:
                assert band["low"] == pytest.approx(want - 0.002 / 0.3, abs=1e-12)
            assert r["li_o_nm"][s] == pytest.approx(0.176, abs=1e-4)
        assert r["difference_kcalmol"] == {"EC-EMC": -2.0, "EC-DMC": -2.5}
        assert r["e_bind_kcalmol"]["EMC"] == pytest.approx(-40.0 - 10.0 * want, abs=1e-3)


def test_band_ignores_the_other_charge_and_the_corners():
    pts = synthetic(1.0) + [dict(p, li_o_nm=9.9) for p in synthetic(0.75)]
    pts.append({"solvent": "EC", "q_li_e": 1.0, "sigma_nm": None, "epsilon_kjmol": None,
                "li_o_nm": 9.9, "e_bind_kcalmol": 0.0})
    assert lm.band(pts, 1.0) == lm.band(synthetic(1.0), 1.0)


def test_table_round_trip():
    rows = [dict(p, lowest_is_carbonyl=True, e_bind_lowest_kcalmol=p["e_bind_kcalmol"])
            for p in synthetic()[:5]]
    out = {"date": "x", "points": lm.to_table(rows)}
    back = json.loads(lm.dumps(out))
    assert back["date"] == "x"
    assert lm.from_table(back["points"]) == rows
    assert lm.dumps(out).count("\n") > len(rows)  # one line per row


def test_li_lj_needs_the_li_mode():
    with pytest.raises(ValueError):
        ld.run(Path("unused"), "exclude", True, lj="package", li_lj=(0.2, 0.1))


# --- with built packages -----------------------------------------------------------------------

# README.md, "Li⁺ LJ alone (2026-12-05, --charges package --no-drude --lj li)":
# (lj, q_Li) -> {solvent: (E_bind kcal/mol, Li–O Å)}; Li–O only where the table prints it.
README_CORNERS = {
    ("package", 1.0): {"EC": (-31.84, 1.97), "EMC": (-30.60, 1.94), "DMC": (-29.86, None)},
    ("li", 1.0): {"EC": (-38.07, 1.77), "EMC": (-37.86, 1.75), "DMC": (-37.03, None)},
    ("package", 0.75): {"EC": (-22.97, 2.02), "EMC": (-21.78, 1.99), "DMC": (-21.24, None)},
    ("li", 0.75): {"EC": (-27.70, 1.81), "EMC": (-27.27, 1.79), "DMC": (-26.66, None)},
}


def packages() -> dict[str, Path]:
    root = os.environ.get("FFCHECK_PACKAGES")
    names = {"EC": "m1_EC.ucsys", "EMC": "m0_EMC.ucsys", "DMC": "m0_DMC.ucsys"}
    if not root or not all((Path(root) / n).exists() for n in names.values()):
        pytest.skip("FFCHECK_PACKAGES not set")
    return {s: Path(root) / n for s, n in names.items()}


@pytest.mark.parametrize("key", list(README_CORNERS))
def test_corners_reproduce_the_readme(key):
    lj, q = key
    for solvent, path in packages().items():
        row = lm.point((str(path), q, lj, None))
        e, d = README_CORNERS[key][solvent]
        assert row["solvent"] == solvent
        assert row["e_bind_kcalmol"] == pytest.approx(e, abs=0.01)
        if d is not None:
            assert row["li_o_nm"] * 10.0 == pytest.approx(d, abs=0.005)


def test_grid_point_at_the_package_li_is_the_package_run():
    path = packages()["EMC"]
    top = ld.load_topology(path)
    li = ld._package_info(path)["Li"][0][0]
    lj = (float(top.sigma_nm[li]), float(top.epsilon_kjmol[li]))
    ref = lm.point((str(path), 1.0, "package", None))
    got = lm.point((str(path), 1.0, "li", lj))
    assert got["e_bind_kcalmol"] == pytest.approx(ref["e_bind_kcalmol"], abs=1e-6)
    assert got["li_o_nm"] == pytest.approx(ref["li_o_nm"], abs=1e-6)
