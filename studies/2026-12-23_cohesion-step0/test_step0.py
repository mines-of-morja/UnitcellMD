"""Tests of step0.py: frame selection, the variant checks and the arithmetic of rules 0a and 0b (written before any
step-0 number). Oracle venv (numpy; no OpenMM needed here):

    tools/oracle/.venv/bin/python -m pytest studies/2026-12-23_cohesion-step0/test_step0.py
"""

from __future__ import annotations

import copy
import importlib.util
import json
import math
from pathlib import Path

import numpy as np
import pytest

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]


def _load(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


step0 = _load("step0", HERE / "step0.py")
CFG = step0.load_config()
R = 8.314462618e-3  # kJ mol⁻¹ K⁻¹ (exact SI value; the report takes ucmd_analysis.constants)
EMC_REF = ROOT / "tools" / "oracle" / "reference" / "molecules" / "EMC" / "system.json"


def test_emc_frames_are_d2s() -> None:
    d2 = _load("d2", ROOT / "studies" / "2026-12-21_m1-emc-cohesion-terms" / "cohesion_terms.py")
    assert list(step0.frame_times(CFG["species"]["EMC"]["times_ps"])) == list(d2.TIMES_PS)
    assert [r["label"] for r in CFG["species"]["EMC"]["runs"]] == [f"emc_s{n}a" for n in d2.RUNS]


def test_frame_counts_are_proposal_bs() -> None:
    """B §3 row 0a: DMC 26 frames (0.25-0.5 ns); EC: 31 frames over the EC study's window 0.5-2 ns."""
    assert len(step0.frame_times(CFG["species"]["DMC"]["times_ps"])) == 26
    assert len(step0.frame_times(CFG["species"]["EC"]["times_ps"])) == 31


def test_select_frames_needs_every_time_stored() -> None:
    stored = np.array([0.0, 10.0, 20.0, 29.9999999, 40.0])
    assert step0.select_frames(stored, np.array([10.0, 30.0])) == [1, 3]
    with pytest.raises(ValueError, match="no stored frame at 25"):
        step0.select_frames(stored, np.array([25.0]))


def test_allowance_is_marked_proposed() -> None:
    text = (HERE / "config.toml").read_text(encoding="utf-8")
    block = text[: text.index("relaxation_allowance_kJ_mol")]
    assert "Proposed, pending the author" in block.split("[rules]")[1]
    assert CFG["rules"]["relaxation_allowance_kJ_mol"] == 2.0


def test_run_settings_read_the_run_toml(tmp_path) -> None:
    run = tmp_path / "study" / "runs" / "x" / "T25C"
    run.mkdir(parents=True)
    (run / "run.toml").write_text(
        'system = "../../../systems/x/minimized.ucsys"\n[output]\ndirectory = "out"\n'
        '[output.trajectory]\nfile = "trajectory.h5"\n'
        '[[providers]]\nkind = "force-field"\ncutoff_nm = 1.1\ncoulomb = "pme"\newald_tolerance = 1e-05\n'
        "dispersion_correction = true\n"
    )
    rs = step0.run_settings(tmp_path, "study/runs/x/T25C/run.toml")
    assert rs["package"] == run / "../../../systems/x/minimized.ucsys"
    assert rs["trajectory"] == run / "out" / "trajectory.h5"
    assert (rs["cutoff_nm"], rs["ewald_tolerance"], rs["tail"]) == (1.1, 1e-5, True)


def test_verdicts_at_the_boundaries() -> None:
    assert step0.verdict_0a(37.02, 38.02, 1.0) == "yes"
    assert step0.verdict_0a(37.0199, 38.02, 1.0) == "no"
    assert step0.verdict_0b(41.02, 38.02, 1.0, 2.0) == "in"
    assert step0.verdict_0b(35.02, 38.02, 1.0, 2.0) == "in"
    assert step0.verdict_0b(41.03, 38.02, 1.0, 2.0) == "out"
    assert step0.verdict_0b(35.01, 38.02, 1.0, 2.0) == "out"


# --- variants against M1 --------------------------------------------------------------------------------------------


def _ref() -> dict:
    return json.loads(EMC_REF.read_text(encoding="utf-8"))


def _scaled(doc: dict, factor: float) -> dict:
    d = copy.deepcopy(doc)
    for a in d["molecule_types"]["EMC"]["atoms"]:
        a["charge_e"] *= factor
    return d


def test_b1_must_be_m1_without_the_factor() -> None:
    ref = _ref()
    rec = step0.compare_to_reference("b1", _scaled(ref, 1 / 1.14), ref)
    assert rec["lj_per_atom_as_m1"] and rec["bonded_as_m1"] and rec["drude_particles"] == 0
    with pytest.raises(ValueError, match="1.14"):
        step0.compare_to_reference("b1", _scaled(ref, 1 / 1.2), ref)


def test_a_variant_must_keep_m1s_lj_and_bonded_terms() -> None:
    ref = _ref()
    other_lj = _scaled(ref, 0.8)
    t = other_lj["molecule_types"]["EMC"]["atoms"][0]["type"]
    other_lj["forcefield"]["atom_types"][t]["epsilon_kjmol"] *= 0.99
    with pytest.raises(ValueError, match="lj_per_atom"):
        step0.compare_to_reference("r1", other_lj, ref)
    other_bond = _scaled(ref, 0.8)
    other_bond["molecule_types"]["EMC"]["bonds"][0]["params"]["k_kjmol_nm2"] *= 1.01
    with pytest.raises(ValueError, match="bonded"):
        step0.compare_to_reference("b2", other_bond, ref)
    with_scale = _scaled(ref, 0.8)
    with_scale["forcefield"]["lj_species_scale"] = [{"molecule_types": ["EMC", "EMC"], "epsilon_scale": 0.97}]
    with pytest.raises(ValueError, match="K_LJ"):
        step0.compare_to_reference("b2", with_scale, ref)
    assert step0.compare_to_reference("r1", with_scale, ref)["k_lj"] == [0.97]


# --- the report --------------------------------------------------------------------------------------------------


def _result(species: str, model: str, n: int, rows: list[dict], select=None) -> dict:
    return {"species": species, "model": model, "n_molecules": n, "select": select, "frames": rows}


def _row(coul: float, lj: float, lj14: float, tail: float, ind: float, alone: float) -> dict:
    return {"coulomb": coul, "lj": lj, "lj14": lj14, "lj_tail": tail, "induction": ind, "alone_total_sum": alone,
            "bond": 0.0, "angle": 1e-9, "dihedral": 0.0, "improper": 0.0}  # fmt: skip


def _dmc_terms(select=None) -> dict:
    """Two frames of 10 molecules per model; the variants differ from m1 by their Coulomb and induction."""
    n = 10
    terms = {}
    for k, m in enumerate(CFG["species"]["DMC"]["models"]):
        rows = [_row(-100.0 + 10 * k, -400.0, 2.0, -20.0, -5.0 * k, -560.0),
                _row(-104.0 + 10 * k, -404.0, 2.0, -20.0, -5.0 * k, -566.0)]  # fmt: skip
        terms[("DMC", m)] = [_result("DMC", m, n, rows, select)]
    return terms


def test_report_rule_0a_arithmetic() -> None:
    cfg = {**CFG, "species": {"DMC": CFG["species"]["DMC"]}}
    res = step0.report(cfg, _dmc_terms(), R)
    s = res["species"]["DMC"]
    rt = R * 298.15
    u_lj = (-400.0 + 2.0 - 20.0 - 404.0 + 2.0 - 20.0) / 2 / 10  # lj + lj14 (cancels in reality) + tail
    u_gas = json.loads((ROOT / "docs/research/emc-literature/dhvap_dmc.json").read_text())["u_gas_mean"]
    relax = -56.3 - u_gas  # ⟨E_alone⟩ per molecule minus ⟨U_gas⟩
    a = s["step_0a"]
    assert s["models"]["m1"]["lj"][0] == pytest.approx(u_lj, abs=1e-12)
    assert a["relaxation"] == pytest.approx(relax, abs=1e-12)
    assert a["lj_only_bound"] == pytest.approx(-u_lj + rt - relax, abs=1e-12)
    assert a["verdict"] == step0.verdict_0a(-u_lj + rt - relax, 38.02, 1.0)
    u_inter = (-102.0 / 10) + u_lj
    assert s["models"]["m1"]["dh_vap_fixed_structure"] == pytest.approx(-u_inter + rt, abs=1e-12)
    assert a["dh_vap_from_frames"] == pytest.approx(-u_inter + rt - relax, abs=1e-12)
    # one run: the error is half the difference of the halves
    assert s["models"]["m1"]["lj"][1] == pytest.approx(0.2, abs=1e-12)
    assert s["models"]["m1"]["bonded_cancel"]
    assert res["relaxation_allowance_kJ_mol"]["status"] == "proposed, pending the author"


def test_report_rule_0b_arithmetic() -> None:
    cfg = {**CFG, "species": {"DMC": CFG["species"]["DMC"]}}
    s = step0.report(cfg, _dmc_terms(), R)["species"]["DMC"]
    rt = R * 298.15
    for k, m in enumerate(CFG["species"]["DMC"]["models"]):
        if m == "m1":
            assert m not in s["step_0b"]
            continue
        u = (-102.0 + 10 * k) / 10 + (-420.0) / 10 + (-5.0 * k) / 10  # frame means: Coulomb, LJ + tail, induction
        b = s["step_0b"][m]
        assert b["dh_vap_fixed_structure"] == pytest.approx(-u + rt, abs=1e-12)
        assert b["verdict"] == step0.verdict_0b(-u + rt, 38.02, 1.0, 2.0)


def test_no_verdict_from_a_smoke_or_a_partial_set() -> None:
    cfg = {**CFG, "species": {"DMC": CFG["species"]["DMC"]}}
    smoke = step0.report(cfg, _dmc_terms(select=[0]), R)["species"]["DMC"]
    assert not smoke["complete"] and smoke["step_0a"]["verdict"] is None
    assert all(b["verdict"] is None for b in smoke["step_0b"].values())
    partial = _dmc_terms()
    del partial[("DMC", "r1")]
    s = step0.report(cfg, partial, R)["species"]["DMC"]
    assert not s["complete"] and s["step_0a"]["verdict"] is None and "r1" not in s["step_0b"]


def test_several_runs_give_the_se_over_runs() -> None:
    runs = [_result("EMC", "m1", 5, [_row(-70.0 - d, -190.0, 0.0, -1.0, 0.0, -100.0)]) for d in (0.0, 1.0, 2.0)]
    mm = step0.model_means(runs)
    means = [(-70.0 - d) / 5 for d in (0.0, 1.0, 2.0)]
    assert mm["coulomb"][0] == pytest.approx(np.mean(means), abs=1e-12)
    assert mm["coulomb"][1] == pytest.approx(np.std(means, ddof=1) / math.sqrt(3), abs=1e-12)
    assert mm["error_kind"] == "SE over runs"
