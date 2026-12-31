"""Tests: each arm changes exactly one kind of term, and the readings follow README section 4 on made-up numbers."""

import copy
import importlib.util
import json
import math
import tomllib
from pathlib import Path

import numpy as np
import pytest

HERE = Path(__file__).resolve().parent


def load(name):
    spec = importlib.util.spec_from_file_location(f"sens_{name}", HERE / f"{name}.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


make, analyze = load("make_package"), load("analyze")


def toy():
    atoms = [
        {"element": e, "charge_e": q, "type": t} for e, q, t in (("C", 0.5, "a"), ("O", -0.6, "b"), ("H", 0.1, "c"))
    ]
    rb = {"form": "ryckaert-bellemans", "params": {"c0": 1.0, "c1": -2.0}}
    return {
        "molecule_types": {"DMC": {"atoms": atoms, "dihedrals": [{"atoms": [0, 1, 0, 1], **copy.deepcopy(rb)},
                                                                 {"atoms": [2, 0, 1, 0], **copy.deepcopy(rb)}]}},
        "forcefield": {"atom_types": {t: {"epsilon_kjmol": 1.0, "sigma_nm": 0.3} for t in "abc"}},
    }  # fmt: skip


def test_one_kind_of_term_changes():
    for kind, f in (("lj_depth", 0.9), ("charges", 1 / 1.14), ("torsions", 0.5)):
        new, old = make.change(toy(), kind, f), toy()
        lj = [t["epsilon_kjmol"] for t in new["forcefield"]["atom_types"].values()]
        assert lj == ([0.9] * 3 if kind == "lj_depth" else [1.0] * 3)
        assert all(t["sigma_nm"] == 0.3 for t in new["forcefield"]["atom_types"].values())
        (m,), (o,) = new["molecule_types"].values(), old["molecule_types"].values()
        assert (m["atoms"] == o["atoms"]) is (kind != "charges")
        assert m["dihedrals"][1] == o["dihedrals"][1]  # methyl rotor: never touched
        assert m["dihedrals"][0]["params"]["c1"] == (-1.0 if kind == "torsions" else -2.0)


def test_a_written_package_is_labelled_and_has_what_the_engine_asks_for(tmp_path, monkeypatch):
    src, out = tmp_path / "m1.ucsys", tmp_path / "q114.ucsys"
    src.mkdir()
    doc = {**toy(), "components": [{"molecule_type": "DMC", "count": 1}], "cell_nm": np.diag([4.0] * 3).tolist()}
    (src / "system.json").write_text(json.dumps(doc))
    np.save(src / "positions.npy", np.zeros((3, 3)))
    monkeypatch.setattr("sys.argv", ["make_package.py", str(src), str(out), "--charges=0.5"])
    assert make.main() == 0
    new = json.loads((out / "system.json").read_text())
    assert new["provenance"].keys() >= {"created_by", "created_utc", "derived_from"}  # E_SCHEMA without created_utc
    assert "never a model" in new["description"]
    assert [a["charge_e"] for a in new["molecule_types"]["DMC"]["atoms"]] == [0.25, -0.3, 0.05]


def test_density_moves_molecules_not_atoms():
    rng = np.random.default_rng(1)
    box = np.full(3, 4.0)
    x = (rng.uniform(0, 4, (50, 1, 3)) + rng.normal(0, 0.1, (50, 12, 3))).reshape(-1, 3) % box
    y, new = make.expand(x, box, 50, 0.98)
    assert np.prod(box) / np.prod(new) == pytest.approx(0.98)
    a, b = x.reshape(50, 12, 3), y.reshape(50, 12, 3)
    a = a - box * np.round((a - a[:, :1]) / box)
    np.testing.assert_allclose(b - b[:, :1], a - a[:, :1], atol=1e-12)


def rows(s_lj=0.05, s_q=0.05, n=-10.0, x_tors=0.02, d0=0.60, eta=False):
    """Arms that follow exact slopes; errors of 2 %."""
    out = {
        "m1": {"D": [d0, 0.02 * d0], "D_YH": [d0 + 0.11, 0.02], "rho": 1.0926, "u": [-49.0, 0.05], "eta": [1.4, 0.1]}
    }
    for k, x, du, rho in (("lj090", s_lj * 3.3, 3.3, 1.0926), ("q114", s_q * 3.9, 3.9, 1.0926),
                          ("tors050", x_tors, 0.1, 1.0926), ("rho098", n * math.log(0.98), 1.0, 0.98 * 1.0926)):  # fmt: skip
        d = d0 * math.exp(x)
        out[k] = {"D": [d, 0.02 * d], "rho": rho, "u": [-49.0 + du, 0.05], "eta": [1.4 * d0 / d, 0.1] if eta else None}
    return out


STEP2 = {"species": {"dmc": {"models": {"m1": {"dh_vap_md_kJ_mol": [51.4, 0.1]}}}}}


def test_equal_slopes_and_support():
    r = analyze.reading(rows(s_lj=0.08, s_q=0.08, eta=True), STEP2)
    assert r["slope_per_kJ_mol"]["verdict"].startswith("at one density, speed follows")
    assert r["slope_per_kJ_mol"]["lj090"][0] == pytest.approx(0.08)
    assert r["density"]["exponent_dlnD_dlnrho"][0] == pytest.approx(-10.0)
    assert r["density"]["D_M1_at_the_outside_density"] > 0.60
    assert r["sum"]["verdict"].startswith("supported")
    assert r["arms"]["q114"]["viscosity_goes_as_1_over_D"]
    assert not r["arms"]["tors050"]["resolved"] and r["arms"]["tors050"]["share_of_gap"] == "one third or less"


def test_refuted_and_term_specific():
    assert analyze.reading(rows(s_lj=0.01, s_q=0.012, n=-2.0), STEP2)["sum"]["verdict"].startswith("REFUTED")
    r = analyze.reading(rows(s_lj=0.02, s_q=0.12), STEP2)
    assert "act differently" in r["slope_per_kJ_mol"]["verdict"]
    assert r["sum"]["verdict"].startswith("undecided")


def test_a_missing_arm_leaves_the_others_readable():
    few = {k: v for k, v in rows().items() if k in ("m1", "q114")}
    r = analyze.reading(few, STEP2)
    assert r["arms"]["q114"]["resolved"] and "sum" not in r and "slope_per_kJ_mol" not in r


def test_plan_has_one_change_per_arm_and_test_1s_protocol():
    plan = tomllib.loads((HERE / "plan.toml").read_text())
    one = tomllib.loads((analyze.NEAT / "plan.toml").read_text())["protocol"]
    assert plan["protocol"] == {k: v for k, v in one.items() if k != "npt_average_ps"}
    assert set(plan["arms"]) == {"lj090", "q114", "tors050", "rho098"}
    assert all(len(a["change"]) == 1 and a["from"]["arm"] == "m1" for a in plan["arms"].values())
    assert plan["arms"]["q114"]["change"]["charges"] == pytest.approx(1 / 1.14, rel=1e-12)
