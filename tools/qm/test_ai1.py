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


MP2_JSON = Path(__file__).resolve().parent / "results" / "li_binding_mp2_aug-cc-pvtz.json"


@pytest.mark.parametrize("solvent", ["EC", "DMC"])
def test_li_dimer_geometry_from_the_mp2_minima(solvent):
    import json
    import math

    rows = [r for r in json.loads(MP2_JSON.read_text()) if f"_{solvent}_" in r["start"]]
    geo = c.li_dimer_geometry(rows[0]["complex_xyz"])
    lines = geo.splitlines()
    assert lines[:3] == ["1 1", lines[1], "--"] and lines[1].startswith("Li ")
    assert lines[3] == "0 1" and lines[-4:] == [
        "units angstrom",
        "symmetry c1",
        "no_reorient",
        "no_com",
    ]
    xyz = [
        (ln.split()[0], [float(v) for v in ln.split()[1:]])
        for ln in lines[1:-4]
        if ln[:2] not in ("--", "0 ")
    ]
    li = xyz[0][1]
    d_o = min(math.dist(li, r) for e, r in xyz[1:] if e == "O")
    assert 1.74 < d_o < 1.78  # MP2/aug-cc-pVTZ Li–O(carbonyl), tools/qm/README.md
    assert sum(e == "C" for e, _ in xyz) == {"EC": 3, "DMC": 3}[solvent]


def test_li_dimer_geometry_rejects_wrong_layouts():
    with pytest.raises(ValueError):
        c.li_dimer_geometry("0 1\nO 0 0 0\nLI 0 0 2\n")
    with pytest.raises(ValueError):
        c.li_dimer_geometry("1 1\nLI 0 0 0\nLi 0 0 3\n")


def saptdft(fixed, disp, wall):
    return {"e_int_kcalmol": fixed, "disp_scheme_e_int_kcalmol": disp, "wall_s": wall}


def rows_b(adz=(-4.9, -50.2, -43.1), atz=(-4.95, -50.0, -43.0), wall_adz=0.5, wall_atz=2.0):
    """rows() with SAPT(DFT) runs: the fixed-scale total is off by +0.8 everywhere, the
    "-disp" total is the given value. sapt2+ has wall 1.0 per system (3.0 in total)."""
    r = rows()
    for row, ea, et in zip(r, adz, atz, strict=True):
        row["levels"]["saptdft-adz"] = saptdft(ea + 0.8, ea, wall_adz)
        row["levels"]["saptdft-atz"] = saptdft(et + 0.8, et, wall_atz)
    return r


def test_derived_levels_and_walls():
    r = rows_b()[0]
    assert c.level_energy(r, "saptdft-adz-disp") == -4.9
    assert c.level_energy(r, "saptdft-adz") == pytest.approx(-4.1)
    assert c.level_wall(r, "saptdft-adz-disp") == 0.5 and c.level_wall(r, "ssapt0") == 1.0
    assert c.level_wall({"levels": {"cbs": {"wall_s": {"a": 1.0, "b": 2.5}}}}, "cbs") == 3.5


def test_gate2b_takes_a_cheaper_passing_saptdft_variant():
    g = c.gate2b(rows_b())
    assert g["ai1_chosen"] == "sapt2+"
    assert not g["levels"]["saptdft-adz"]["pass"]  # the fixed-scale variant is 0.8 off
    assert g["levels"]["saptdft-adz-disp"]["pass"] and g["levels"]["saptdft-atz-disp"]["pass"]
    assert g["levels"]["saptdft-adz-disp"]["wall_s_total"] == 1.5
    assert g["best"] == g["chosen"] == "saptdft-adz-disp"


def test_gate2b_keeps_ai1_when_saptdft_is_slower_or_fails():
    slow = c.gate2b(rows_b(wall_adz=5.0, wall_atz=5.0))
    assert slow["best"] == "saptdft-adz-disp" and slow["chosen"] == "sapt2+"
    off = c.gate2b(rows_b(adz=(-4.9, -52.0, -43.1), atz=(-4.95, -50.0, -41.0)))
    assert off["best"] is None and off["chosen"] == "sapt2+"


def test_gate2b_chooses_saptdft_when_ai1_chose_none():
    r = rows_b(wall_adz=50.0, wall_atz=50.0)
    del r[2]["levels"]["sapt2+"]
    g = c.gate2b(r)
    assert g["ai1_chosen"] is None and g["chosen"] == "saptdft-adz-disp"


def test_partial_saptdft_withholds_the_choice():
    # AI-1b started but one system has no aTZ run yet: the rule cannot be applied, even though
    # AI-1's own level passes (found 2026-12-08: the report named AI-1's level as chosen)
    r = rows_b()
    del r[2]["levels"]["saptdft-atz"]
    g = c.gate2b(r)
    assert g["ai1b_started"] and not g["ai1b_complete"] and g["chosen"] is None
    assert g["ai1_chosen"] == "sapt2+"
    full = c.gate2b(rows_b())
    assert full["ai1b_started"] and full["ai1b_complete"]
    none = c.gate2b(rows())
    assert not none["ai1b_started"] and none["chosen"] == "sapt2+"


def test_grac_shift_and_all_electron_rule():
    assert c.grac_shift(0.4637, -0.3277) == pytest.approx(0.1360)  # water-like numbers
    with pytest.raises(ValueError):
        c.grac_shift(0.30, -0.35)  # −HOMO above the IP
    with pytest.raises(ValueError):
        c.grac_shift(0.46, 0.01)
    assert c.ip_all_electron([3], +1)  # Li+ → Li2+ has no valence electron
    assert not c.ip_all_electron([8, 1, 1], 0)
    assert not c.ip_all_electron([3, 8, 1, 1], +1)


def test_report_has_an_ai1b_section_only_with_saptdft_runs():
    assert "AI-1b" not in ai1_report.report(rows(), ["synthetic"])
    r = rows_b()
    for row in r:
        for run in ("saptdft-adz", "saptdft-atz"):
            lv = row["levels"][run]
            lv |= {k: 0.0 for k in ("elst_kcalmol", "exch_kcalmol", "ind_kcalmol", "disp_kcalmol",
                                    "disp_scheme_disp_kcalmol")}  # fmt: skip
    text = ai1_report.report(r, ["synthetic"])
    assert "AI-1 as run (frozen-core reference): sapt2+" in text
    assert "Fitting level for AI-2: saptdft-adz-disp" in text
    del r[0]["levels"]["saptdft-atz"]
    text = ai1_report.report(r, ["synthetic"])
    assert "Fitting level for AI-2: pending (AI-1b" in text and "so far: sapt2+" in text


def test_merge_rows_combines_inputs_and_rejects_duplicates():
    a = [{"system": "S66-1", "name": "w", "levels": {"cbs": {"e_int_kcalmol": -4.9}}}]
    b = [{"system": "S66-1", "name": "w", "levels": {"saptdft-adz": {}}, "grac": {"A": {}}}]
    m = ai1_report.merge_rows(a + b)
    assert len(m) == 1 and set(m[0]["levels"]) == {"cbs", "saptdft-adz"} and "A" in m[0]["grac"]
    with pytest.raises(ValueError):
        ai1_report.merge_rows(a + a)


def with_li_geometry(r):
    for row in r:
        if row["system"].startswith("Li-"):
            row["geometry"] = "1 1\nLi 0 0 0\n--\n0 1\nO 0 0 1.8\nunits angstrom"
    return r


def test_cv_scheme_is_pending_without_cbs_cv_and_rejudges_li_with_it():
    r = with_li_geometry(rows())
    assert c.has_li(r[1]) and not c.has_li(r[0])
    assert c.gate2(r)["chosen"] == "sapt2+"  # as run: unchanged
    pending = c.gate2(r, scheme="cv")
    assert not pending["complete"] and pending["chosen"] is None
    assert "Fitting level for AI-2: pending" in ai1_report.report(r, ["synthetic"])
    # cbs-cv 1 kcal/mol deeper on both Li systems: sapt2+ (-50.3, -43.2) is now 0.7/0.8 above
    # the reference but within 2 %; sSAPT0 (-50.6, -42.5) has EC − DMC still off by 1.1
    r[1]["levels"]["cbs-cv"] = {"e_int_kcalmol": -51.0}
    r[2]["levels"]["cbs-cv"] = {"e_int_kcalmol": -44.0}
    g = c.gate2(r, scheme="cv")
    assert g["complete"]
    assert g["levels"]["sapt2+"]["deviation_kcalmol"]["Li-EC"] == pytest.approx(0.7)
    assert g["levels"]["sapt2+"]["deviation_kcalmol"]["S66-1"] == pytest.approx(0.15)
    assert g["chosen"] == "sapt2+"
    text = ai1_report.report(r, ["synthetic"])
    assert (
        "Fitting level for AI-2: sapt2+" in text and "| Li-EC | -50.00 | -51.00 | -1.00 |" in text
    )


def test_frozen_cores_except_li():
    ec = [6] * 3 + [8] * 3 + [1] * 4
    assert c.frozen_cores_except_li([3, *ec]) == 6
    assert c.frozen_cores_except_li([3]) == 0
    assert c.frozen_cores_except_li([8, 1, 1]) == 1


def test_focal_point_adds_the_mp2_basis_increment_to_the_small_basis_cc_energy():
    assert c.focal_point(-76.30, -76.25, -76.33) == pytest.approx(-76.38, abs=1e-12)
    # one-electron: SCF in all three
    assert c.focal_point(-4.4999, -4.4999, -4.5000) == pytest.approx(-4.5000)


def test_ip_check_bound_and_empty_input():
    ok = c.ip_check(
        [{"name": "w", "fp": 0.4660, "ref": 0.4658}, {"name": "n", "fp": 0.3530, "ref": 0.3557}]
    )
    assert ok["pass"] and ok["max_abs_diff_hartree"] == pytest.approx(0.0027)
    bad = c.ip_check([{"name": "n", "fp": 0.3500, "ref": 0.3557}])
    assert not bad["pass"]  # 0.0057 > 0.004
    assert not c.ip_check([])["pass"]


def test_the_report_names_each_ip_method():
    direct = "DF-CCSD(T)/aug-cc-pvtz (Li aug-cc-pwcvtz), RHF/UHF, frozen core False"
    fp = "focal point: DF-CCSD(T)/aug-cc-pvdz + [DF-MP2/aug-cc-pvtz - DF-MP2/aug-cc-pvdz], RHF/UHF"
    vdz = "focal point: DF-CCSD(T)/cc-pvdz + [DF-MP2/aug-cc-pvtz - DF-MP2/cc-pvdz], RHF/UHF"
    assert [ai1_report.ip_method({"method": m}) for m in (direct, fp, vdz)] == [
        "direct",
        "fp",
        "fp-vdz",
    ]


# Issue #118: plausibility of the coupled FDDS dispersion of SAPT(DFT)
RESULTS = Path(__file__).resolve().parent / "results"


def saptdft_runs(name):
    import json

    for row in json.loads((RESULTS / name).read_text()):
        for run in c.AI1B_RUNS:
            if run in row["levels"]:
                yield row["system"], run, row["levels"][run]


def disp_pair(lv):
    v = lv["variables_kcalmol"]
    return v["DISP20"], v["DISP20,U"]


def test_disp_ratio_range_passes_every_valid_s66_run():
    runs = list(saptdft_runs("ai1_s66.json"))
    assert len(runs) == 8
    for system, run, lv in runs:
        check = c.disp_ratio_check(*disp_pair(lv))
        assert check["pass"], (system, run, check)
        assert check["reason"] is None


def test_disp_ratio_range_rejects_every_bare_li_run():
    runs = list(saptdft_runs("ai1_li.json"))
    assert len(runs) == 8
    for system, run, lv in runs:
        check = c.disp_ratio_check(*disp_pair(lv))
        assert not check["pass"], (system, run, check)
        assert check["disp20_over_disp20u"] < 0.06 and "outside" in check["reason"]


def test_disp_ratio_check_bounds_and_degenerate_input():
    lo, hi = c.DISP_RATIO_RANGE
    assert c.disp_ratio_check(-lo, -1.0)["pass"] and c.disp_ratio_check(-hi, -1.0)["pass"]
    assert not c.disp_ratio_check(-(lo - 1e-4), -1.0)["pass"]
    assert not c.disp_ratio_check(-(hi + 1e-4), -1.0)["pass"]
    assert not c.disp_ratio_check(0.2, -1.0)["pass"]  # repulsive coupled dispersion
    zero = c.disp_ratio_check(-0.5, 0.0)
    assert not zero["pass"] and zero["disp20_over_disp20u"] is None
    assert not c.disp_ratio_check(float("nan"), -1.0)["pass"]


def test_flag_implausible_saptdft_marks_the_result_and_keeps_its_values():
    lv = {"e_int_kcalmol": -50.56, "variables_kcalmol": {"DISP20": -0.0073, "DISP20,U": -0.4878}}
    reason = c.flag_implausible_saptdft(lv, -0.0073, -0.4878)
    assert reason and lv["invalid"] == reason and lv["e_int_kcalmol"] == -50.56
    assert lv["disp_ratio_check"]["pass"] is False
    ok = {"e_int_kcalmol": -4.67}
    assert c.flag_implausible_saptdft(ok, -2.7446, -3.5145) is None
    assert "invalid" not in ok and ok["disp_ratio_check"]["pass"]


def test_stored_li_saptdft_results_are_flagged_invalid_with_values_kept():
    for system, run, lv in saptdft_runs("ai1_li.json"):
        assert "#118" in lv["invalid"], (system, run)
        assert lv["disp_ratio_check"]["pass"] is False
        assert isinstance(lv["e_int_kcalmol"], float)
    assert not any("invalid" in lv for _, _, lv in saptdft_runs("ai1_s66.json"))


def test_an_invalid_result_counts_as_missing_in_the_gates_and_the_report():
    r = rows_b()
    for row in r:
        for run in c.AI1B_RUNS:
            row["levels"][run] |= {k: 0.0 for k in ("elst_kcalmol", "exch_kcalmol",
                                                    "ind_kcalmol", "disp_kcalmol",
                                                    "disp_scheme_disp_kcalmol")}  # fmt: skip
    assert c.gate2b(r)["chosen"] == "saptdft-adz-disp"
    r[1]["levels"]["saptdft-adz"]["invalid"] = "Disp20/Disp20,u = 0.0150 outside [0.5, 1.0]"
    assert c.level_energy(r[1], "saptdft-adz") is None
    assert c.level_energy(r[1], "saptdft-adz-disp") is None
    g = c.gate2b(r)
    assert not g["levels"]["saptdft-adz-disp"]["pass"] and not g["levels"]["saptdft-adz"]["pass"]
    assert g["levels"]["saptdft-atz-disp"]["pass"] and g["best"] == "saptdft-atz-disp"
    assert g["chosen"] == "sapt2+"  # aTZ (6 s in all) is slower than sapt2+ (3 s)
    text = ai1_report.report(r, ["synthetic"])
    assert "| Li-EC | saptdft-adz |" in text and "**invalid**" in text
