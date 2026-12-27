"""Known answers for analyze.py and reference.py (README §5.3, §6, §7).

    ../../ucmd-analysis/.venv/bin/python -m pytest test_analyze.py
"""

from __future__ import annotations

import math
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).parent))
import analyze
import reference


def test_reference_is_the_one_of_2026_11_27():
    g = analyze.reference()
    assert [round(g[m]["value"], 3) for m in ("1", "2", "3")] == [1.078, 1.389, 1.760]
    assert [round(g[m]["uncertainty"], 3) for m in ("1", "2", "3")] == [0.029, 0.075, 0.146]
    old = Path(__file__).parents[1] / "2026-11-27_a17-nacl-jc-spce" / "reference.json"
    assert (Path(__file__).parent / "reference.json").read_text() == old.read_text()


def test_the_printed_fit_reproduces_table_iv_where_the_paper_says_it_does():
    ref = reference.reference()
    table = [-0.138, -0.29, -0.34, -0.31, -0.24, 0.03, 0.28, 0.60, 0.82]
    fit = ref["printed_fit_vs_table_IV"]
    assert all(abs(f - t) <= 0.075 for f, t in zip(fit[2:], table[2:], strict=True))
    assert ref["chi2_per_dof"] > 1  # the reason for the Birge ratio


def test_criterion_band():
    # 3 mol/kg: band 2 sqrt(0.05^2 + 0.146^2) = 0.3087
    assert analyze.verdict(1.70, 0.05, 1.76, 0.146, True)["verdict"] == "pass"
    assert analyze.verdict(1.40, 0.05, 1.76, 0.146, True)["verdict"] == "FAIL"
    assert analyze.verdict(1.76 - 0.308, 0.05, 1.76, 0.146, True)["verdict"] == "pass"
    assert analyze.verdict(1.76 - 0.310, 0.05, 1.76, 0.146, True)["verdict"] == "FAIL"


def test_precision_condition_turns_a_pass_into_not_resolved_but_never_hides_a_fail():
    # 2 mol/kg: SE 0.2 > sigma_ref 0.075, so the band (0.427) would admit the ideal value 1
    assert analyze.verdict(1.0, 0.2, 1.389, 0.075, True)["verdict"] == "not resolved"
    assert analyze.verdict(1.0, 0.2, 1.389, 0.075, False)["verdict"] == "pass"  # 1 mol/kg has no condition
    assert analyze.verdict(0.5, 0.2, 1.389, 0.075, True)["verdict"] == "FAIL"
    # with SE <= sigma_ref the band at 2 and 3 mol/kg excludes Gamma = 1 (design §9.5 item 2)
    for m in ("2", "3"):
        g = analyze.reference()[m]
        assert analyze.verdict(1.0, g["uncertainty"], g["value"], g["uncertainty"], True)["verdict"] == "FAIL"


def test_at_1_mol_per_kg_the_band_excludes_gamma_1_only_below_se_0_026():
    g = analyze.reference()["1"]
    se_max = math.sqrt(((g["value"] - 1.0) / 2) ** 2 - g["uncertainty"] ** 2)
    assert round(se_max, 3) == 0.026
    assert analyze.verdict(1.0, se_max - 1e-4, g["value"], g["uncertainty"], False)["verdict"] == "FAIL"
    assert analyze.verdict(1.0, se_max + 1e-4, g["value"], g["uncertainty"], False)["verdict"] == "pass"


def test_overall_verdict():
    ok = dict.fromkeys(analyze.JUDGED, "pass")
    assert analyze.overall(True, ok) == "pass"
    assert analyze.overall(False, ok) == "incomplete"  # Step 0 must have passed
    assert analyze.overall(None, ok) == "incomplete"
    assert analyze.overall(True, {**ok, "nacl_m2_w4000": "not resolved"}) == "not resolved"
    assert analyze.overall(True, {**ok, "nacl_m1_w4000": "not resolved: still refused at 102 ns: x"}) == "not resolved"
    assert analyze.overall(True, {**ok, "nacl_m1_w4000": "FAIL", "nacl_m2_w4000": "not resolved"}) == "FAIL"
    assert analyze.overall(True, {**ok, "nacl_m3_w4000": "not judged: blocks too short"}) == "incomplete"
    assert analyze.overall(True, {"nacl_m1_w4000": "pass"}) == "incomplete"
    assert analyze.overall(True, {**ok, "nacl_m3_w2000": "FAIL"}) == "pass"  # the size check is reported only


def test_extension_rule_reads_only_the_se():
    rule = analyze.extension_decision
    assert rule("nacl_m3_w4000", 0.10, False, 42.0) == "complete"  # 0.10 <= 0.146
    assert rule("nacl_m3_w4000", 0.20, False, 42.0) == "extend"
    assert rule("nacl_m2_w4000", 0.08, False, 82.0) == "extend"  # 82 + 20 = 102 is still allowed
    assert rule("nacl_m2_w4000", 0.08, False, 102.0).startswith("complete: cap")
    assert rule("nacl_m1_w4000", 0.50, False, 42.0) == "complete"  # no precision condition at 1 mol/kg
    assert rule("nacl_m1_w4000", None, True, 42.0) == "extend"  # refused blocks: continued (2026-11-27)
    assert rule("nacl_m3_w2000", None, True, 42.0) == "complete"  # the size check is never extended
    # the rule's inputs: no value of Gamma
    assert analyze.extension_decision.__code__.co_varnames[:4] == ("system", "se", "refused", "length_ns")


def test_extension_segments_end_at_102_ns():
    lengths, n = [42.0], 42.0
    while analyze.extension_decision("nacl_m3_w4000", 1.0, False, n) == "extend":
        n += analyze.SEGMENT_NS
        lengths.append(n)
    assert lengths == [42.0, 62.0, 82.0, 102.0]


def test_length_reads_the_timestep_of_the_run(tmp_path, monkeypatch):
    monkeypatch.setattr(analyze, "run_dir", lambda name: tmp_path / name)
    for name, dt_fs, steps in (("a", 2.0, 21_000_000), ("b", 1.0, 42_000_000)):
        (tmp_path / name).mkdir()
        (tmp_path / name / "run.toml").write_text(f"[run]\ntimestep_fs = {dt_fs}\nsteps = {steps}\n")
        assert analyze.length_ns(name) == pytest.approx(42.0)


def test_ln_gamma_uses_gamma_minus_1():
    # Gamma - 1 constant c: integral c ln 3
    val, err = analyze.trapezoid_ln_gamma({1.0: (1.5, 0.1), 2.0: (1.5, 0.1), 3.0: (1.5, 0.1)})
    assert val == pytest.approx(0.5 * math.log(3.0))
    w = np.array([0.5 * math.log(2), 0.5 * math.log(3), 0.5 * math.log(1.5)])
    assert err == pytest.approx(0.1 * math.sqrt(float(np.sum(w**2))))
    # with Gamma_ref the rule gives 0.394 (Mester's fit itself: 0.371; Gamma instead of Gamma - 1 would give 1.49)
    ref = {float(k): (v["value"], 0.0) for k, v in analyze.reference().items()}
    assert round(analyze.trapezoid_ln_gamma(ref)[0], 3) == 0.394
    fit = reference.reference()["printed_fit_vs_table_IV"]
    assert round(fit[5] - fit[3], 3) == 0.371  # rows of m = 3 and m = 1
    diff, derr = analyze.table_iv_difference(analyze.ledger_table_iv())
    assert diff == pytest.approx(0.34) and derr == pytest.approx(math.hypot(0.05, 0.05))


def ideal_trajectory(n_salt: int, n_water: int, frames: int, box_nm: float, seed: int):
    """Independent uniform positions of every molecule: an ideal-gas mixture of Na, Cl and water."""
    from ucmd_analysis.io import Trajectory, system_from_json

    water = [{"mass_amu": 15.9994, "charge_e": -0.8476}, {"mass_amu": 1.008, "charge_e": 0.4238},
             {"mass_amu": 1.008, "charge_e": 0.4238}]  # fmt: skip
    doc = {
        "components": [{"molecule_type": "Na", "count": n_salt}, {"molecule_type": "Cl", "count": n_salt},
                       {"molecule_type": "water", "count": n_water}],
        "molecule_types": {
            "Na": {"atoms": [{"mass_amu": 22.98977, "charge_e": 1.0}], "bonds": [], "formal_charge_e": 1},
            "Cl": {"atoms": [{"mass_amu": 35.453, "charge_e": -1.0}], "bonds": [], "formal_charge_e": -1},
            "water": {"atoms": water, "bonds": [{"atoms": [0, 1]}, {"atoms": [0, 2]}], "formal_charge_e": 0},
        },
    }  # fmt: skip
    rng = np.random.default_rng(seed)
    centres = rng.uniform(0, box_nm, size=(frames, 2 * n_salt + n_water, 3))
    offsets = np.array([[0.0, 0.0, 0.0], [0.08, 0.06, 0.0], [-0.08, 0.06, 0.0]])
    waters = (centres[:, 2 * n_salt:, None, :] + offsets).reshape(frames, 3 * n_water, 3)
    x = np.concatenate([centres[:, : 2 * n_salt], waters], axis=1)
    boxes = np.repeat((np.eye(3) * box_nm)[None], frames, axis=0)
    return Trajectory(system_from_json(doc), np.arange(frames) * 5000, np.arange(frames) * 10.0, x, boxes, {})


def test_analysis_chain_on_an_ideal_mixture():
    """The study's glue around ucmd-analysis: for an ideal-gas mixture S_ab = delta_ab, so Newman's TDF is 1 and the
    molal one the solvent's share of the species, x_w = N_w / (2 N_salt + N_w) (design §3, Eq. 1; mine)."""
    n_salt, n_water = 40, 360
    out = analyze.analyse_trajectory(ideal_trajectory(n_salt, n_water, 400, 4.0, 11), scan=((4.0, "scalar"),))
    primary = out[analyze.PRIMARY]
    assert "refused" not in primary, primary
    molal, newman = primary["TDF_molal"], primary["TDF_newman"]
    x_w = n_water / (2 * n_salt + n_water)
    assert abs(molal["whole_run"] - x_w) < 4 * molal["sem"] + 0.02
    assert abs(newman["whole_run"] - 1.0) < 4 * newman["sem"] + 0.02
    assert primary["_meta"]["validation"]["electrolyte_target_passed"] is False
    assert "scalar_k4" in out and out["volume_per_500_water_nm3"] == pytest.approx(64.0 * 500 / n_water)


def test_refused_blocks_are_continued_and_not_resolved_at_the_cap():
    out = analyze.analyse_trajectory(ideal_trajectory(10, 90, 30, 3.0, 12), scan=())  # blocks of 3 frames
    out["T_com_valid"] = True
    assert "refused" in out[analyze.PRIMARY]
    assert analyze.judge("nacl_m1_w4000", out, 42.0)["verdict"].startswith("not judged")
    assert analyze.judge("nacl_m1_w4000", out, 102.0)["verdict"].startswith("not resolved")


def test_a_run_with_its_molecule_centres_off_t0_is_not_judged():
    out = analyze.analyse_trajectory(ideal_trajectory(40, 360, 400, 4.0, 13), scan=())
    out["T_com_valid"] = False
    assert analyze.judge("nacl_m2_w4000", out, 42.0)["verdict"].startswith("not judged: T_com")
