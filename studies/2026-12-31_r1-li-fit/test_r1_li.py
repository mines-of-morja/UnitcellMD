"""Tests of r1_li.py and of the committed result (oracle venv, no packages and no local/ needed).

tools/oracle/.venv/bin/python -m pytest studies/2026-12-31_r1-li-fit
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pytest

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import r1_li as s

RESULT = json.loads((HERE / "result" / "r1_li_fit.json").read_text())
INPUTS = s.REPO / "tools" / "qm" / "r1_inputs"
AT_MINIMUM = 3  # index of offset 0 among the ten points of every curve


def case(bad: tuple[str, ...] = (), l4: tuple[bool | None, ...] = (True, True, None, True)) -> dict:
    curves = {sp: {b: f"{b} {sp}" not in bad for b in ("L1", "L2", "L3")} for sp in s.CARBONATES}
    pairs = ("EC - DMC", "EC - EMC", "PC - EC", "VC - EC")
    return {"curves": curves, "L4": [{"pair": p, "pass": v} for p, v in zip(pairs, l4, strict=True)]}


def test_the_rule_takes_s_then_p_then_none():
    good = case()
    assert s.misses(good) == []  # the missing PC curve is no miss
    assert s.select(good, case(("L1 EC",))) == "S"
    assert s.select(case(("L3 VC",)), good) == "P"  # the held-out VC counts for S
    assert s.select(case(l4=(True, False, None, True)), good) == "P"
    assert s.select(case(("L2 DMC",)), case(("L2 EC",))) is None


@pytest.mark.parametrize("block", ["fits", "sensitivity_printed_q", "frozen", "li_f"])
def test_committed_verdicts_follow_from_the_committed_numbers(block):
    blocks = {
        "fits": RESULT["fits"].values(),
        "sensitivity_printed_q": RESULT["sensitivity_printed_q"]["fits"].values(),
        "frozen": RESULT["diagnosis"]["fits_with_self_dipoles_frozen_out"].values(),
        "li_f": [RESULT["li_f_pf6_face"]],
    }
    for c in blocks[block]:
        for ev in c["curves"].values():
            z = np.array(ev["z"])
            assert z[AT_MINIMUM] == pytest.approx(ev["residual_at_min_kcalmol"] / ev["b_at_min_kcalmol"], abs=1e-3)
            assert ev["L1"] == (abs(ev["residual_at_min_kcalmol"]) <= ev["b_at_min_kcalmol"])
            rms = float(np.sqrt(np.mean(z**2)))
            assert ev["weighted_rms"] == pytest.approx(rms, abs=1e-3)
            assert ev["L2"] == (rms <= 1.0 and np.abs(z).max() <= 2.0)
            assert ev["L3"] == (abs(ev["ff_min_offset_angstrom"]) <= 0.03)
        for d in c["L4"]:
            if d["error_kcalmol"] is not None:
                assert d["pass"] == (abs(d["error_kcalmol"]) <= 0.5)
        assert c["misses"] == s.misses(c)


def test_no_variant_is_selected_and_the_held_out_points_were_not_used():
    assert RESULT["selected_variant"] is None is s.select(RESULT["fits"]["S"], RESULT["fits"]["P"])
    assert RESULT["L5"].startswith("not evaluated") and RESULT["L6"].startswith("not evaluated")
    assert "provisional" in RESULT["status"] and "candidate" in RESULT["status"]
    files = [c["file"] for c in RESULT["curves"].values()]
    assert files and all("r1_li_scan_" in name for name in files)


def test_the_recorded_charges_sum_exactly():
    sums = RESULT["r1_params"]["charge_sums"]
    assert set(sums) == {"EC", "EMC", "DMC", "VC", "Li", "PF6"}
    assert all(v["exact"] for v in sums.values())


def test_a_wrong_charge_sum_is_seen(tmp_path):
    def write(q):
        atoms = [{"name": f"X{i}", "q_e": x, "alpha_lumped_A3": 1.0} for i, x in enumerate(q)]
        path = tmp_path / "p.json"
        path.write_text(json.dumps({"generated": {}, "species": {"X": {"charge": 0, "atoms": atoms}}}))
        return s.params_record(path)

    good, bad = write([0.3, -0.1, -0.2]), write([0.3, -0.1, -0.199999])  # 0.3 - 0.1 - 0.2 is not 0 in binary floats
    assert good["charge_sums"]["X"]["exact"] and not bad["charge_sums"]["X"]["exact"]
    assert good["sha256_of_q_and_alpha"] != bad["sha256_of_q_and_alpha"]


def test_printed_params_change_the_charges_only():
    solvents, species = {"molecule_types": {}}, {}
    for sp in (*s.SHARED, "VC", "PF6"):
        doc = json.loads((INPUTS / f"{sp}.json").read_text())
        atoms = [{"name": n, "element": e} for n, e in zip(doc["names"], doc["elements"], strict=True)]
        solvents["molecule_types"][sp] = {"atoms": atoms, "bonds": [{"atoms": list(b)} for b in doc["bonds"]]}
        species[sp] = {"atoms": [{**a, "q_e": 9.0, "alpha_lumped_A3": float(i)} for i, a in enumerate(atoms)]}
    out = s.printed_params({"species": species}, solvents)["species"]
    assert "VC" not in out  # the paper prints no VC
    for sp, net in {"EC": 0, "EMC": 0, "DMC": 0, "PF6": -1}.items():
        assert sum(a["q_e"] for a in out[sp]["atoms"]) == pytest.approx(net, abs=1e-3)
        assert [a["alpha_lumped_A3"] for a in out[sp]["atoms"]] == [a["alpha_lumped_A3"] for a in species[sp]["atoms"]]
    assert out["PF6"]["atoms"][0]["q_e"] == 1.34


@pytest.mark.parametrize("form", ["12-6", "exp-6"])
def test_wall_fit_recovers_its_own_form(form):
    curve = s.f.load_curve(s.QM / "r1_li_scan_EC.json")

    def term(r):
        wall = 5000.0 * r**-12.0 if form == "12-6" else 9000.0 * np.exp(-4.5 * r)
        return wall - 100.0 * r**-6.0

    # E_rest is chosen so that this term is exactly what the QM curve leaves
    spline = s.CubicSpline(curve.r_angstrom, curve.e_qm_kcalmol)
    got = s.wall_fit(curve, lambda r: spline(r) - term(r), form)
    assert got["max_abs_z"] == 0.0 and got["L1"] and got["L2"]
    assert got["ff_min_offset_angstrom"] == pytest.approx(s.qm_minimum(curve), abs=2e-3)
    if form == "exp-6":
        assert got["decay_per_angstrom"] == 4.5 and not got["decay_at_scan_edge"]


def test_the_tail_budget_adds_up():
    for d in RESULT["diagnosis"]["decomposition"].values():
        b = dict(d["tail_budget_at_plus_2"])
        assert b.pop("missing") == pytest.approx(sum(b.values()), abs=0.03)


def test_superposition_and_atom_order_of_the_free_geometry():
    """tail_qm's geometry functions: a rotated, shifted and reordered copy comes back exactly."""
    curve = s.f.load_curve(s.QM / "r1_li_scan_DMC.json")
    x = curve.partner_nm / s.NM
    rng = np.random.default_rng(1)
    q, _ = np.linalg.qr(rng.normal(size=(3, 3)))
    q *= np.sign(np.linalg.det(q))
    order = rng.permutation(len(x))
    el = [curve.elements[i] for i in order]
    bond = s.f.perceive_bonds(curve.elements, curve.partner_nm)[np.ix_(order, order)]
    m = {"unique": ["a"], "elements": el, "bonds": [tuple(map(int, b)) for b in np.argwhere(np.triu(bond))],
         "conformers": {"a": {"esp": {"xyz_angstrom": (x[order] @ q + 3.0).tolist()}}}}  # fmt: skip
    rmsd, name, z = s.tail_qm.free_partner(m, curve.elements, x)
    heavy = np.array([e != "H" for e in curve.elements])
    assert name == "a" and rmsd < 1e-10
    assert z[heavy] == pytest.approx(x[heavy], abs=1e-9)
