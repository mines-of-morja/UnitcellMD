"""Tests of BW-3's plan and code (written before any energy of the picked pairs and trimers was computed).

ucmd-analysis/.venv/bin/python -m pytest studies/2026-12-31_bw3-pairs-trimers     # all but the OpenMM test
tools/oracle/.venv/bin/python  -m pytest studies/2026-12-31_bw3-pairs-trimers     # also the Drude trimer
"""

import importlib.util
import json
import math
from pathlib import Path

import numpy as np
import pytest

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("bw3", HERE / "bw3.py")
bw3 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(bw3)
sb, d3 = bw3.sb, bw3.d3


def geometry(name: str):
    return json.loads((bw3.GEOMETRIES / f"{name}.json").read_text())


# --- sample size ------------------------------------------------------------------------------------------------------


def test_design_starts_from_the_published_numbers():
    dmc, emc = bw3.design("dmc"), bw3.design("emc")
    assert dmc["rho_old"] == pytest.approx(1.188, abs=5e-4) and emc["rho_old"] == pytest.approx(1.154, abs=5e-4)
    assert dmc["s"] / math.sqrt(12) == pytest.approx(0.099, abs=5e-4)  # set B README §8
    assert emc["s"] / math.sqrt(12) == pytest.approx(0.052, abs=5e-4)  # D3 README §6
    assert (dmc["n_for_2se_0p10"], emc["n_for_2se_0p10"]) == (47, 13)


def test_planned_sizes_bring_two_se_below_the_band():
    for solvent, n in bw3.PLAN.items():
        assert 2 * bw3.design(solvent)["s"] / math.sqrt(n) < d3.SAPT2P_BAND
        assert n <= bw3.PICKED[solvent]


def test_chance_of_a_reading_against_a_simulation():
    """p_overbinds and p_overbinds_pooled against 200 000 normal draws with D3's rule applied to each."""
    rng = np.random.default_rng(3)
    s, n = 0.34, 24
    new = 1.15 + rng.normal(0, s / math.sqrt(n), 200_000)
    margin = max(2 * s / math.sqrt(n), 0.10)
    assert bw3.p_overbinds(1.15, s, n) == pytest.approx(np.mean(new - 1 > margin), abs=0.005)
    pooled = (12 * 1.19 + n * (new - 0.15)) / (12 + n)
    margin = max(2 * s / math.sqrt(12 + n), 0.10)
    assert bw3.p_overbinds_pooled(1.0, s, n, 1.19) == pytest.approx(np.mean(pooled - 1 > margin), abs=0.005)


# --- picked pairs -----------------------------------------------------------------------------------------------------


@pytest.mark.parametrize("solvent", ["dmc", "emc"])
def test_picked_pairs_follow_d3s_rule(solvent):
    pairs = geometry(f"pairs_{solvent}")
    assert len(pairs) == bw3.PICKED[solvent]
    assert len({(p["run"], p["time_ps"]) for p in pairs}) == len(pairs)  # one pair per frame
    assert len({p["id"] for p in pairs}) == len(pairs)
    heavy = np.array([e != "H" for e in pairs[0]["elements"]])
    for p in pairs:
        a, b = np.array(p["a_nm"])[heavy], np.array(p["b_nm"])[heavy]
        d = np.linalg.norm(a[:, None] - b[None], axis=-1).min()
        assert d == pytest.approx(p["closest_heavy_nm"]) and d < d3.CONTACT_NM
        assert p["xyz"] == sb.xyz_text(p["elements"], p["a_nm"], p["b_nm"])
        assert p["xyz_sha256"] == sb.sha256(p["xyz"])
        assert not any("energy" in k or "kj" in k.lower() for k in p)  # never picked by energy


def test_new_pairs_are_not_the_old_ones():
    for solvent in ("dmc", "emc"):
        old = {i.replace("dmc_", "dmc_a_") for i in bw3.old_ids(solvent)}
        assert len(old) == 12
        new = {p["id"] for p in geometry(f"pairs_{solvent}")}
        assert not old & (new | {bw3.swapped(i) for i in new})


def test_dmc_runs_alternate_so_that_any_first_n_are_balanced():
    assert [p["run"] for p in geometry("pairs_dmc")] == ["a", "b"] * 24


def test_swapped_exchanges_the_molecules():
    assert bw3.swapped("emc_s2a_t550_m183_m275") == "emc_s2a_t550_m275_m183"


# --- trimers ----------------------------------------------------------------------------------------------------------


def test_contact_trimers_of_a_small_graph():
    adj = np.zeros((5, 5), bool)
    for i, j in ((0, 1), (1, 2), (0, 2), (2, 3)):  # a triangle 0-1-2 with a tail 2-3; 4 is alone
        adj[i, j] = adj[j, i] = True
    t = bw3.contact_trimers(adj)
    assert t["compact"] == [(0, 1, 2)]
    assert sorted(t["open"]) == [(2, 0, 3), (2, 1, 3)]


def test_contact_trimers_against_the_matrix_count():
    rng = np.random.default_rng(5)
    a = rng.random((40, 40)) < 0.2
    adj = np.triu(a, 1) | np.triu(a, 1).T
    m = adj.astype(int)
    triangles, paths = np.trace(m @ m @ m) // 6, (m.sum(1) * (m.sum(1) - 1) // 2).sum()
    t = bw3.contact_trimers(adj)
    assert len(t["compact"]) == triangles and len(t["open"]) == paths - 3 * triangles
    everyone = [frozenset(x) for k in t for x in t[k]]
    assert len(set(everyone)) == len(everyone)


def test_contacts_and_trimer_cross_the_box_edge():
    elements, heavy = ["C", "H"], np.array([True, False])
    box = np.full(3, 3.0)
    one = np.array([[0.0, 0.0, 0.0], [0.1, 0.0, 0.0]])
    mol = np.array(
        [one + c for c in ([0.05, 1, 1], [2.75, 1, 1], [0.35, 1, 1], [1.5, 1, 1])]
    )  # 1 touches 0 over the edge
    adj = bw3.contact_matrix(mol, box, heavy)
    assert sorted(map(tuple, np.argwhere(np.triu(adj)))) == [(0, 1), (0, 2)]
    t = bw3.make_trimer(mol, box, heavy, elements, (0, 1, 2), "open")
    assert t["closest_heavy_nm"] == pytest.approx([0.3, 0.3, 0.6])
    assert t["xyz"].count("--") == 2 and t["xyz"].count("0 1\n") == 3
    with pytest.raises(ValueError, match="expected compact"):
        bw3.make_trimer(mol, box, heavy, elements, (0, 1, 2), "compact")


@pytest.mark.parametrize("solvent", ["dmc", "emc"])
def test_picked_trimers(solvent):
    data = geometry(f"trimers_{solvent}")
    trimers = data["trimers"]
    assert {k: sum(t["kind"] == k for t in trimers) for k in bw3.CLASSES} == bw3.TRIMERS
    assert len({(t["run"], t["time_ps"]) for t in trimers}) == len(trimers)
    for t in trimers:
        assert t["xyz_sha256"] == sb.sha256(bw3.trimer_text(t["elements"], *t["x_nm"]))
        assert sum(d < bw3.CONTACT_NM for d in t["closest_heavy_nm"]) == {"compact": 3, "open": 2}[t["kind"]]
        assert not any("energy" in k or "kj" in k.lower() for k in t)


# --- energies ---------------------------------------------------------------------------------------------------------


def test_three_body_energy_of_a_pair_additive_function_is_zero():
    e1, e2 = {"A": 1.0, "B": 2.0, "C": -0.5}, {"AB": -3.0, "AC": 0.7, "BC": -1.1}
    e = {**e1, "AB": e2["AB"] + 3.0, "AC": e2["AC"] + 0.5, "BC": e2["BC"] + 1.5}
    e["ABC"] = sum(e1.values()) + sum(e2.values())
    assert bw3.three_body(e) == pytest.approx(0, abs=1e-14)
    assert bw3.pair_sum(e) == pytest.approx(sum(e2.values()))
    e["ABC"] += 0.25
    assert bw3.three_body(e) == pytest.approx(0.25)


def atm_atoms(x, damped):
    """ATM of three single atoms (one per 'molecule'), C6 = 40 for every pair, so C9 = 40^1.5."""
    return bw3.atm([np.array([p], float) for p in x], ["C"], np.full((3, 3), 40.0), damped=damped)


def test_atm_analytic_cases():
    r, c9 = 7.0, 40.0**1.5
    equilateral = [[0, 0, 0], [r, 0, 0], [r / 2, r * math.sqrt(3) / 2, 0]]
    assert atm_atoms(equilateral, False) == pytest.approx(c9 * (1 + 3 / 8) / r**9)  # repulsive
    line = [[0, 0, 0], [r, 0, 0], [2 * r, 0, 0]]
    assert atm_atoms(line, False) == pytest.approx(-2 * c9 / (8 * r**9))  # attractive
    beta = -0.31 * 2 * 3.34 + 3.43
    f = 1 - math.exp(-beta * r) * sum((beta * r) ** k / math.factorial(k) for k in range(7))
    assert atm_atoms(equilateral, True) == pytest.approx(f**3 * c9 * 11 / 8 / r**9)


def test_a_drude_model_has_a_three_body_energy_and_a_fixed_charge_model_has_none():
    pytest.importorskip("openmm")
    packages = bw3.REPO / "studies/2026-12-23_cohesion-step0/local/packages"
    if not (packages / "dmc_r1.ucsys").exists():
        pytest.skip("cohesion step 0's packages are not built (README §8)")
    doc = json.loads((packages / "dmc_r1.ucsys" / "system.json").read_text())
    x = np.array(geometry("trimers_dmc")["trimers"][0]["x_nm"][0])
    t = {"id": "test", "point": "test", "kind": "compact", "elements": geometry("trimers_dmc")["trimers"][0]["elements"],
         "x_nm": [x, x + [0.5, 0, 0], x + [0, 0.5, 0]]}  # fmt: skip
    (row,) = bw3.model_e3(doc, "DMC", [t])
    assert abs(row["e3_coulomb_kjmol"]) < 1e-9 and abs(row["e3_lj_kjmol"]) < 1e-9
    assert abs(row["e3_induction_kjmol"]) > 1e-3
    far = {**t, "x_nm": [x, x + [50, 0, 0], x + [0, 50, 0]]}
    assert abs(bw3.model_e3(doc, "DMC", [far])[0]["e3_total_kjmol"]) < 1e-6


# --- reports ----------------------------------------------------------------------------------------------------------


def fake_pairs(n: int, scale: float, level="sapt2+", basis="aug-cc-pvdz"):
    ff, qm = [], []
    for k in range(n):
        e = -2.0 - 0.01 * k  # kcal/mol
        ff.append({"id": f"p{k}", "total_kjmol": scale * e * d3.KJ_PER_KCAL, "coulomb_kjmol": 0.0,
                   "lj_kjmol": scale * e * d3.KJ_PER_KCAL})  # fmt: skip
        qm.append({"id": f"p{k}", "level": level, "basis": basis, "e_int_kcalmol": e, "elst_kcalmol": 0.1,
                   "ind_kcalmol": -0.1, "exch_kcalmol": 1.0, "disp_kcalmol": e - 1.0})  # fmt: skip
    return ff, qm


def test_pair_reading_needs_exactly_the_planned_pairs_at_the_reading_level():
    assert bw3.report_pairs("dmc", *fake_pairs(48, 1.2))["reading"] == "M1 overbinds the pairs"
    assert bw3.report_pairs("dmc", *fake_pairs(48, 1.05))["reading"].startswith("M1 agrees")
    part = bw3.report_pairs("dmc", *fake_pairs(47, 1.2))
    assert part["reading"] is None and "47 of 48" in part["reading_withheld"]
    assert bw3.report_pairs("dmc", *fake_pairs(48, 1.2, basis="jun-cc-pvdz"))["reading"] is None


def test_pooled_is_an_estimate_without_a_reading():
    p = bw3.pooled("dmc", bw3.report_pairs("dmc", *fake_pairs(48, 1.0)))
    assert p["n"] == 60 and 1.0 < p["sum_ratio"] < bw3.old_report("dmc")["total_vs_total"]["sum_ratio"]
    assert "reading" not in p


def fake_trimers(e3_kjmol: float, model_kjmol: float, missing: int = 0):
    kj = bw3.d3_kj_per_hartree()
    kinds = ["compact", "open"] * 6
    picked = {"solvent": "dmc", "trimers_per_molecule": {"compact": {"mean": 4.0}, "open": {"mean": 20.0}},
              "trimers": [{"id": str(i), "kind": k} for i, k in enumerate(kinds)]}  # fmt: skip
    zero = {"scf": 0.0, "mp2": 0.0}
    qm = [{"id": str(i), "level": "mp2-adz",
           "energies_hartree": {**{s: dict(zero) for s in bw3.SUBSETS}, "ABC": {"scf": (e3_kjmol + 0.001 * i) / kj, "mp2": 0.0}}}
          for i in range(len(kinds) - missing)]  # fmt: skip
    at = [{"id": str(i), "atm_tt_kjmol": 0.0} for i in range(len(kinds))]
    return picked, qm, at, {"r1": [{"id": str(i), "e3_total_kjmol": model_kjmol} for i in range(len(kinds))]}


def test_trimer_report_per_molecule_and_readings():
    res = bw3.report_trimers(*fake_trimers(0.5, 0.0))  # 24 trimers per molecule x 0.5 = 12 kJ/mol
    assert res["per_molecule_kjmol"]["qm"][0] == pytest.approx(12.0, abs=0.3)
    assert res["reading"] == "the three-body term carries at least half of the excess"
    assert res["model_minus_mp2_kjmol"]["r1"]["reading"] == "differs"
    res = bw3.report_trimers(*fake_trimers(0.05, 0.05))
    assert res["reading"] == "the three-body term carries less than half of the excess"
    assert res["model_minus_mp2_kjmol"]["r1"]["reading"] == "agrees"
    res = bw3.report_trimers(*fake_trimers(0.05, 0.05, missing=1))
    assert res["reading"] is None and res["model_minus_mp2_kjmol"]["r1"]["reading"] is None


def test_mp2p5_is_the_mean_of_mp2_and_mp3():
    picked, qm, at, models = fake_trimers(0.0, 0.0)
    kj = bw3.d3_kj_per_hartree()
    for r in qm:
        for s, e in r["energies_hartree"].items():
            e.update(mp3=0.0) if s != "ABC" else e.update(scf=1 / kj, mp2=0.2 / kj, mp3=0.4 / kj)
    row = bw3.report_trimers(picked, qm, at, models)["trimers"][0]
    assert row["mp2"] == pytest.approx(1.2) and row["mp2p5"] == pytest.approx(1.3)


def test_trimer_reading_band():
    assert bw3.trimer_reading(6.0, 0.5, 12.0) == "not decided"
    assert bw3.trimer_reading(8.0, 0.5, 12.0).startswith("the three-body term carries at least")
    assert bw3.trimer_reading(-3.0, 0.5, 12.0).startswith("the three-body term carries less")
