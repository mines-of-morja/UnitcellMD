"""Tests of cohesion step 2: the package transforms and the analysis, on analytic cases and step 0's result.

ucmd-analysis/.venv/bin/python -m pytest studies/2026-12-31_cohesion-step2/test_step2.py
"""

from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import pytest

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import analyze as a
import make_packages as mp

STEP0 = json.loads(a.STEP0.read_text())


# --- make_packages --------------------------------------------------------------------------------------------------


def molecule(charges, types=("X.a", "X.b")):
    atoms = [{"name": f"A{i}", "element": "C", "mass_amu": 12.011, "type": t, "charge_e": q}
             for i, (q, t) in enumerate(zip(charges, types, strict=True))]  # fmt: skip
    return {
        "molecule_types": {"X": {"atoms": atoms, "bonds": [[0, 1]], "angles": [], "dihedrals": [], "impropers": [],
                                 "formal_charge_e": 0, "description": "m1"}},
        "forcefield": {"combination_rule": "geometric", "scale_14_lj": 0.5, "scale_14_coulomb": 0.5,
                       "atom_types": {"X.a": {"sigma_nm": 0.3, "epsilon_kjmol": 0.2},
                                      "X.b": {"sigma_nm": 0.25, "epsilon_kjmol": 0.1}}},
        "provenance": {"notes": "charge model 1.14*CM1A-LBCC"},
    }  # fmt: skip


def test_b1_divides_every_charge_by_1_14():
    q = mp.b1_charges(molecule([0.57, -0.57])["molecule_types"]["X"]["atoms"])
    assert q == pytest.approx([0.5, -0.5], abs=1e-15)


def test_b1_refuses_another_charge_model():
    doc = molecule([0.1, -0.1])
    doc["provenance"] = {"notes": "RESP"}
    with pytest.raises(SystemExit, match="1.14"):
        mp.check_charge_model(doc)


def test_b2_takes_only_the_charges():
    m1, b2 = molecule([0.3, -0.3]), molecule([0.4, -0.4])
    b2["molecule_types"]["X"]["description"] = "qm-pol"  # descriptions may differ
    assert mp.b2_charges(m1, b2, "X") == [0.4, -0.4]


@pytest.mark.parametrize(
    "change, match",
    [
        (lambda d: d["molecule_types"]["X"]["atoms"][1].update(mass_amu=13.0), "atom 1"),
        (lambda d: d["molecule_types"]["X"]["atoms"][0].update(type="X.b"), "atom 0"),
        (lambda d: d["molecule_types"]["X"].update(bonds=[]), "bonds"),
        (lambda d: d["forcefield"]["atom_types"]["X.a"].update(epsilon_kjmol=0.3), "LJ of type X.a"),
        (lambda d: d["forcefield"].update(scale_14_coulomb=0.8333), "scale_14_coulomb"),
        (lambda d: d["molecule_types"]["X"]["atoms"][0].update(charge_e=0.4 + 2e-9), "sum to"),
    ],
)
def test_b2_refuses_any_other_difference(change, match):
    m1, b2 = molecule([0.3, -0.3]), molecule([0.4, -0.4])
    change(b2)
    with pytest.raises(SystemExit, match=match):
        mp.b2_charges(m1, b2, "X")


def test_gas_copy_is_one_molecule_without_cell():
    g = mp.gas_copy({**molecule([0.1, -0.1]), "periodicity": [True] * 3, "cell_nm": [[1, 0, 0]] * 3,
                     "components": [{"molecule_type": "X", "count": 500}], "atom_count": 1000}, "X", "gas")  # fmt: skip
    assert g["periodicity"] == [False] * 3 and g["cell_nm"] is None
    assert g["components"] == [{"molecule_type": "X", "count": 1}] and g["atom_count"] == 2


# --- analyze --------------------------------------------------------------------------------------------------------


@pytest.mark.parametrize("species", ["EMC", "DMC"])
def test_b1_by_coulomb_scaling_reproduces_step0(species):
    # step 0 computed B1 on the frames; the scaling rule used for EC's B1 must give the same number
    sp = STEP0["species"][species]
    got = a.b1_from_terms(sp["models"]["m1"], sp["RT_kJ_mol"])
    assert got == pytest.approx(sp["models"]["b1"]["dh_vap_fixed_structure"], abs=1e-9)


def test_ec_b1_fixed_structure_is_derived_from_m0():
    fx = a.fixed_structure(STEP0, "EC", "b1")
    assert "1.14^2" in fx["how"] and 56.0 < fx["value"] < 57.0  # 62.55 minus about 6 kJ/mol of Coulomb


def test_dh_vap_definition():
    rt = a.GAS_CONSTANT_KJ_PER_MOL_K * 298.15
    assert math.isclose(a.dh_vap(-10.0, -60.0, 298.15), 50.0 + rt)


def test_block_mean_se_known_blocks():
    x = [float(i // 10) for i in range(50)]
    m, se = a.block_mean_se(x, 5)
    assert m == 2.0 and math.isclose(se, math.sqrt(2.5) / math.sqrt(5))


def write_thermo(path: Path, end_ps: float, partial_tail: bool = False) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    lines = ["# step\ttime_ps\tpotential_kjmol\tvolume_nm3"]
    for k in range(int(end_ps * 10) + 1):  # every 0.1 ps
        t = k / 10
        lines.append(f"{k * 100}\t{t}\t{-1000.0 if t > 500 else 0.0}\t100.0")
    text = "\n".join(lines) + "\n"
    path.write_text(text + ("999999\t2" if partial_tail else ""))


def test_read_thermo_window_and_partial_last_line(tmp_path):
    f = tmp_path / "thermo.tsv"
    write_thermo(f, 2000.0, partial_tail=True)
    out = a.read_thermo(f, 500.0, 2000.0, ("potential_kjmol",))
    assert set(out["potential_kjmol"]) == {-1000.0} and len(out["potential_kjmol"]) == 15000


def test_read_thermo_unfinished_and_missing(tmp_path):
    f = tmp_path / "thermo.tsv"
    write_thermo(f, 1500.0)
    with pytest.raises(a.NotFinished):
        a.read_thermo(f, 500.0, 2000.0, ("potential_kjmol",))
    with pytest.raises(a.NotFinished):
        a.read_thermo(tmp_path / "none.tsv", 500.0, 2000.0, ("potential_kjmol",))


def tables(md: dict) -> dict:
    """Per-species tables as analyze() builds them, from {key_model: (fixed, md)}."""
    targets = {"emc": 40.35, "dmc": 38.02, "ec": 60.96}
    out = {k: {"target_dh_vap": {"value": v}, "models": {}} for k, v in targets.items()}
    for km, (fx, m) in md.items():
        key, model = km.split("_")
        out[key]["models"][model] = {"dh_vap_fixed_kJ_mol": fx, "dh_vap_md_kJ_mol": [m, 0.05],
                                     "relaxation_r_kJ_mol": fx - m}  # fmt: skip
    return out


def test_rules_allowance_holds_and_sides():
    sp = tables({"emc_b1": (51.6, 50.0), "emc_b2": (48.0, 46.5), "dmc_b1": (47.7, 46.0), "dmc_b2": (43.2, 41.5),
                 "ec_b1": (56.6, 56.0)})  # fmt: skip
    r = a.rules(sp, 1.0, 2.0, complete=True)
    assert r["R2a"]["verdict"] == "holds" and r["R2a"]["max_abs_r_kJ_mol"] == pytest.approx(1.7)
    assert r["R2b"]["per_species"]["emc"]["side"] == "above"
    assert r["R2d"]["verdict"] == "no single charge factor"


def test_rules_allowance_fails_and_no_verdict_when_incomplete():
    sp = tables({"emc_b1": (51.6, 49.0), "emc_b2": (48.0, 47.0), "dmc_b1": (47.7, 46.0), "dmc_b2": (43.2, 38.3),
                 "ec_b1": (56.6, 60.5)})  # fmt: skip
    r = a.rules(sp, 1.0, 2.0, complete=True)
    assert r["R2a"]["verdict"] == "does not hold"
    assert r["R2b"]["per_species"]["dmc"]["side"] == "within"
    assert r["R2d"]["verdict"] == "not excluded by B1"
    r = a.rules(sp, 1.0, 2.0, complete=False)
    assert r["R2a"]["verdict"] is None and r["R2d"]["verdict"] is None
    assert r["R2b"]["per_species"]["dmc"]["side"] is None


def test_target_rows():
    t = json.loads(a.TARGETS.read_text())
    assert a.target_row(t, "DMC (neat)", "enthalpy of vaporization", 25)["value"] == 38.02  # the primary row
    assert a.target_row(t, "EC (neat)", "enthalpy of vaporization", 39)["value"] == 60.96
    assert a.target_row(t, "EMC (neat)", "density", 25)["value"] == 1.00688
    assert a.target_row(t, "EC (neat)", "density", 39)["T_C"] == 39.85  # primary row within 1 K


def test_fixed_structure_error_from_step0():
    fx = a.fixed_structure(STEP0, "DMC", "b2")
    assert fx["se"] == STEP0["species"]["DMC"]["models"]["b2"]["inter"][1] and "step 0" in fx["how"]
    assert a.fixed_structure(STEP0, "EC", "b1")["se"] is None  # derived: no error given
