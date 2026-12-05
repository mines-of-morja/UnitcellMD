"""ai1_common.py and ai1_report.py on synthetic results (no Psi4).

tools/oracle/.venv/bin/python -m pytest tools/qm/test_ai1.py
"""

import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))
import ai1_common as c
import ai1_report


def test_helgaker_is_exact_for_x_minus_3_convergence():
    e_cbs, a = -0.412, 0.37
    e3, e4 = e_cbs + a / 27, e_cbs + a / 64
    assert c.helgaker_corl(e3, e4, 3, 4) == pytest.approx(e_cbs, abs=1e-14)
    with pytest.raises(ValueError):
        c.helgaker_corl(e3, e4, 4, 3)


def test_active_electrons():
    assert c.active_electrons([3], +1) == 0  # bare Li+: 1s frozen, nothing left
    assert c.active_electrons([8, 1, 1], 0) == 8  # water
    ec = [6] * 3 + [8] * 3 + [1] * 4
    assert c.active_electrons(ec, 0) == 46 - 12
    assert c.active_electrons([3, *ec], +1) == 34  # Li+·EC: Li 1s frozen
    with pytest.raises(ValueError):
        c.core_pairs(19)


def test_within_uses_the_larger_tolerance():
    assert c.within(-20.3, -20.0, 0.1, 0.02)  # 2 % of 20 = 0.4
    assert not c.within(-4.75, -4.5, 0.1, 0.02)  # 0.25 > max(0.1, 0.09)


def sapt(total, ssapt0=None):
    lv = {"e_int_kcalmol": total, "elst_kcalmol": 0.0, "exch_kcalmol": 0.0,
          "ind_kcalmol": 0.0, "disp_kcalmol": 0.0, "wall_s": 1.0}  # fmt: skip
    if ssapt0 is not None:
        lv["ssapt0_e_int_kcalmol"] = ssapt0
    return lv


def rows():
    return [
        {"system": "S66-1", "name": "Water Dimer", "reference_kcalmol": -4.918,
         "levels": {"cbs": {"e_int_kcalmol": -4.95}, "sapt0": sapt(-5.8, -4.9),
                    "sapt2+": sapt(-4.8)}},
        {"system": "Li-EC", "name": "Li+ EC",
         "levels": {"cbs": {"e_int_kcalmol": -50.0}, "sapt0": sapt(-53.0, -50.6),
                    "sapt2+": sapt(-50.3)}},
        {"system": "Li-DMC", "name": "Li+ DMC",
         "levels": {"cbs": {"e_int_kcalmol": -43.0}, "sapt0": sapt(-45.0, -42.5),
                    "sapt2+": sapt(-43.2)}},
    ]  # fmt: skip


def test_gate1():
    g = c.gate1(rows())
    assert [x["system"] for x in g] == ["S66-1"]
    assert g[0]["pass"] and g[0]["diff"] == pytest.approx(-0.032)
    bad = rows()
    bad[0]["levels"]["cbs"]["e_int_kcalmol"] = -5.1
    assert not c.gate1(bad)[0]["pass"]


def test_gate2_picks_the_cheapest_passing_level():
    g = c.gate2(rows())
    # sapt0 misses Li-EC by 3; sSAPT0 is within 2 % per system but EC − DMC is off by 1.1
    assert not g["levels"]["sapt0"]["pass"]
    assert g["levels"]["ssapt0"]["ec_minus_dmc_deviation_kcalmol"] == pytest.approx(-1.1)
    assert not g["levels"]["ssapt0"]["pass"]
    assert g["levels"]["sapt2+"]["pass"]
    assert g["chosen"] == "sapt2+"
    # a level not computed for every system never passes
    assert not g["levels"]["sapt2+(3)dmp2"]["pass"]


def test_gate2_missing_level_on_one_system_fails():
    r = rows()
    del r[2]["levels"]["sapt2+"]
    assert c.gate2(r)["chosen"] is None


def test_report_withholds_the_choice_when_gate1_fails():
    text = ai1_report.report(rows(), ["synthetic"])
    assert "Gate 1: pass" in text and "Fitting level for AI-2: sapt2+" in text
    bad = rows()
    bad[0]["levels"]["cbs"]["e_int_kcalmol"] = -5.5
    text = ai1_report.report(bad, ["synthetic"])
    assert "Gate 1: not passed" in text and "no level is chosen" in text
