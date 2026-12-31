"""pol_r1_common.py without Psi4: RESP, equivalence, the α split, Eq. 14, conformer geometry.

tools/oracle/.venv/bin/python -m pytest tools/qm/test_pol_r1.py
"""

import json
import math
import sys
from pathlib import Path

import numpy as np
import pytest

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import pol_r1_common as c

ROOT = HERE.parents[1]
INPUTS = HERE / "r1_inputs"

# EC in template order (C00 carbonyl C, O01 carbonyl O, O02/O05 ring O, C03/C04, H06-H09):
# graph only, geometry from a fixed made-up but non-degenerate test shape below
EC_EL = ["C", "O", "O", "C", "C", "O", "H", "H", "H", "H"]
EC_BONDS = [(1, 0), (2, 0), (3, 2), (4, 3), (5, 4), (5, 0), (6, 3), (7, 3), (8, 4), (9, 4)]
EC_XYZ = 10 * np.array([[0.1489, -0.0121, 0.0166], [0.2752, -0.0195, -0.001],
                        [0.0738, 0.0972, 0.0569], [-0.0526, 0.0808, -0.0082],
                        [-0.0729, -0.0706, -0.0005], [0.0587, -0.1179, -0.0025],
                        [-0.1328, 0.1359, 0.0407], [-0.0454, 0.1099, -0.115],
                        [-0.1335, -0.1054, -0.0844], [-0.1195, -0.0983, 0.0975]])  # fmt: skip


def esp_of(xyz, pts, q):
    d = np.linalg.norm(pts[:, None, :] - xyz[None, :, :], axis=2) / c.BOHR_ANGSTROM
    return (q[None, :] / d).sum(axis=1)


def test_constants_from_codata():
    assert c.DEBYE_PER_EBOHR == pytest.approx(2.541746, abs=1e-6)
    assert c.ANGSTROM3_PER_BOHR3 == pytest.approx(0.148185, abs=1e-6)


def test_topological_classes_of_ec():
    cl = c.topological_classes(EC_EL, EC_BONDS)
    assert cl[2] == cl[5] and cl[3] == cl[4] and len({cl[i] for i in (6, 7, 8, 9)}) == 1
    assert len(set(cl)) == 5  # carbonyl C, carbonyl O, ring O, CH2 C, H


def test_ch_groups_of_ec():
    assert c.ch_groups(EC_EL, EC_BONDS) == [3, 4, 6, 7, 8, 9]


def test_mk_points_lie_outside_the_shells():
    radii = [c.MK_RADII_ANGSTROM[e] for e in EC_EL]
    pts = c.mk_points(EC_XYZ, radii)
    d = np.linalg.norm(pts[:, None, :] - EC_XYZ[None, :, :], axis=2)
    assert np.all(d >= 1.4 * np.asarray(radii)[None, :] - 1e-9)
    assert 300 < len(pts) < 3000


def test_resp_recovers_point_charges_without_restraint():
    q_true = np.array([0.9, -0.6, -0.4, 0.2, 0.2, -0.4, 0.025, 0.025, 0.025, 0.025])
    pts = c.mk_points(EC_XYZ, [c.MK_RADII_ANGSTROM[e] for e in EC_EL])
    esp = esp_of(EC_XYZ, pts, q_true)
    n = len(EC_EL)
    q = c.resp_stage([EC_XYZ], [pts], [esp], 0.0, list(range(n)), [True] * n, None, [0.0] * n)
    assert np.max(np.abs(q - q_true)) < 1e-6
    assert q.sum() == pytest.approx(0.0, abs=1e-12)


def test_resp_charge_constraint_and_equivalence_hold_with_restraint():
    rng = np.random.default_rng(1)
    q_true = np.array([0.9, -0.6, -0.4, 0.2, 0.2, -0.4, 0.025, 0.025, 0.025, 0.025])
    pts = c.mk_points(EC_XYZ, [c.MK_RADII_ANGSTROM[e] for e in EC_EL])
    esp = esp_of(EC_XYZ, pts, q_true) + 1e-4 * rng.standard_normal(len(pts))
    res = c.resp_two_stage(EC_EL, EC_BONDS, [EC_XYZ], [pts], [esp], 0.0)
    q = np.array(res["charges"])
    assert q.sum() == pytest.approx(0.0, abs=1e-10)
    assert q[2] == pytest.approx(q[5], abs=1e-12) and q[3] == pytest.approx(q[4], abs=1e-12)
    assert np.ptp(q[6:]) < 1e-12
    assert np.max(np.abs(q - q_true)) < 0.05  # the restraint pulls the heavy atoms slightly


def test_resp_is_invariant_under_rotation():
    rng = np.random.default_rng(2)
    q_true = np.array([0.9, -0.6, -0.4, 0.2, 0.2, -0.4, 0.025, 0.025, 0.025, 0.025])
    pts = c.mk_points(EC_XYZ, [c.MK_RADII_ANGSTROM[e] for e in EC_EL])
    esp = esp_of(EC_XYZ, pts, q_true) + 1e-4 * rng.standard_normal(len(pts))
    a = np.array(c.resp_two_stage(EC_EL, EC_BONDS, [EC_XYZ], [pts], [esp], 0.0)["charges"])
    th = 0.7
    rot = np.array([[math.cos(th), -math.sin(th), 0], [math.sin(th), math.cos(th), 0], [0, 0, 1]])
    shift = np.array([3.0, -1.0, 2.0])
    b = np.array(c.resp_two_stage(EC_EL, EC_BONDS, [EC_XYZ @ rot.T + shift],
                                  [pts @ rot.T + shift], [esp], 0.0)["charges"])  # fmt: skip
    assert np.max(np.abs(a - b)) < 1e-9


def test_resp_frozen_group_must_not_mix():
    n = 3
    with pytest.raises(ValueError):
        c.resp_stage([np.eye(3)], [np.ones((1, 3)) * 5], [np.zeros(1)], 0.0, [0, 0, 1],
                     [True, False, True], np.zeros(n), [0.0] * n)  # fmt: skip


def test_alpha_from_dipoles_sign():
    a_true = np.array([[10.0, 0.5, 0.0], [0.5, 12.0, 0.0], [0.0, 0.0, 9.0]])
    lam = 1e-3
    mu0 = np.array([0.1, 0.0, -0.3])
    # field F = −λ e_b, μ = μ0 + α F
    plus = np.array([mu0 - a_true[:, b] * lam for b in range(3)])
    minus = np.array([mu0 + a_true[:, b] * lam for b in range(3)])
    assert np.allclose(c.alpha_from_dipoles(plus, minus, lam), a_true)


def test_alpha_split_sums_to_a_and_lumps():
    free = {"C": 12.0, "O": 5.0, "H": 4.5}
    ratios = [0.8, 1.1, 0.9, 0.75, 0.75, 0.9, 0.5, 0.5, 0.5, 0.5]
    a = c.alpha_volume_split(6.6, EC_EL, ratios, free)
    assert sum(a) == pytest.approx(6.6, abs=1e-12)
    lumped = c.lump_hydrogens(a, EC_EL, EC_BONDS)
    assert sum(lumped) == pytest.approx(6.6, abs=1e-12)
    assert all(lumped[i] == 0.0 for i in range(6, 10))
    assert lumped[3] == pytest.approx(a[3] + a[6] + a[7])


def test_eq14_reproduces_the_paper_from_its_own_tables():
    """Same check as docs/research/opls-pol/check.py: Eq. 14 from Tables 8-10 within 1.5 %."""
    doc = json.loads((ROOT / "docs/research/opls-pol/parameters.json").read_text())
    sp = {**doc["molecules"], **doc["ions"]}
    n = 0
    for p in doc["pairs"]:
        if "K_LJ" not in p:
            continue
        k, s = sp[p["species_1"]], sp[p["species_2"]]
        val = c.k_lj_eq14(p["r_com_A"], k["A"], s["A"], k["Q"], s["Q"], k["mu_debye"],
                          s["mu_debye"])  # fmt: skip
        assert val == pytest.approx(p["K_LJ"], rel=0.015)
        n += 1
    assert n == 8


def test_eq14_neutral_pairs_do_not_depend_on_r():
    assert c.k_lj_eq14(3.0, 6.6, 8.9, 0, 0, 6.0, 1.0) == c.k_lj_eq14(9.0, 6.6, 8.9, 0, 0, 6.0, 1.0)


def test_boltzmann_weights():
    w = c.boltzmann_weights([0.0, 0.0])
    assert w == pytest.approx([0.5, 0.5])
    kt = c.K_B_J_K * c.T_BOLTZMANN_K / c.HARTREE_J
    w = c.boltzmann_weights([0.0, kt])
    assert w[1] / w[0] == pytest.approx(math.exp(-1))


def test_set_dihedral_and_ring_detection():
    dmc = json.loads((INPUTS / "DMC.json").read_text())
    el, bonds = dmc["elements"], dmc["bonds"]
    xyz = np.array(dmc["template_xyz_angstrom"])
    dh = c.carbonate_dihedrals(el, bonds)
    assert len(dh) == 2
    for target in (0.0, 180.0, -65.0):
        y = c.set_dihedral(xyz, bonds, *dh[0], target)
        got = math.radians(c.dihedral(y, *dh[0]))
        assert math.cos(got) == pytest.approx(math.cos(math.radians(target)), abs=1e-9)
        assert math.sin(got) == pytest.approx(math.sin(math.radians(target)), abs=1e-9)
        core = [dh[0][0], dh[0][1], dh[0][2]]  # carbonyl O, C and the ether O stay put
        assert np.abs(y[core] - xyz[core]).max() < 1e-9
    with pytest.raises(ValueError):
        c.side_of(len(EC_EL), EC_BONDS, 2, 3)  # ring bond
    assert c.carbonate_dihedrals(EC_EL, EC_BONDS) == []


def test_inputs_cover_the_target_and_their_conformers():
    for sp in c.TARGET_SPECIES:
        d = json.loads((INPUTS / f"{sp}.json").read_text())
        assert d["species"] == sp
        assert len(d["elements"]) == len(d["template_xyz_angstrom"]) == len(d["names"])
        for s in d["starts"]:
            assert len(s["xyz_angstrom"]) == len(d["elements"])
    names = {sp: [s["conformer"] for s in json.loads((INPUTS / f"{sp}.json").read_text())["starts"]]
             for sp in ("EC", "DMC", "EMC", "VC", "PF6")}  # fmt: skip
    assert len(names["EC"]) == 1 and len(names["VC"]) == 1 and len(names["PF6"]) == 1
    assert len(names["DMC"]) == 2 and len(names["EMC"]) == 6


def test_kabsch_rmsd_is_zero_for_rigid_motion():
    th = 1.1
    rot = np.array([[1, 0, 0], [0, math.cos(th), -math.sin(th)], [0, math.sin(th), math.cos(th)]])
    assert c.kabsch_rmsd(EC_XYZ, EC_XYZ @ rot.T + 4.0) < 1e-12


LI_EC = """1 1
LI 0.0 0.0 3.0
O 0.0 0.0 1.24
C 0.0 0.0 0.0
O 0.0 1.1 -0.7
O 0.0 -1.1 -0.7
"""


def test_scan_geometry_moves_only_li_along_the_axis():
    q, el, xyz = c.parse_complex_xyz(LI_EC)
    assert q == 1 and el[0] == "Li" and c.scan_anchor(el, xyz) == 1
    for off in c.SCAN_OFFSETS_A:
        y, r = c.scan_geometry(el, xyz, off)
        assert r == pytest.approx(1.76 + off)
        assert np.linalg.norm(y[0] - y[1]) == pytest.approx(1.76 + off)
        assert np.allclose(y[1:], xyz[1:])
        assert np.allclose(y[0, :2], 0.0)


def test_scan_offaxis_turns_by_thirty_degrees():
    _, el, xyz = c.parse_complex_xyz(LI_EC)
    axis = xyz[0] - xyz[1]
    for o in ("inplane+", "inplane-", "outofplane"):
        y, _ = c.scan_geometry(el, xyz, 0.0, o)
        v = y[0] - y[1]
        cos = v @ axis / np.linalg.norm(v) / np.linalg.norm(axis)
        assert math.degrees(math.acos(cos)) == pytest.approx(30.0)
    y_in, _ = c.scan_geometry(el, xyz, 0.0, "inplane+")
    y_out, _ = c.scan_geometry(el, xyz, 0.0, "outofplane")
    assert abs(y_in[0, 0]) < 1e-12  # the carbonate plane is x = 0
    assert abs(y_out[0, 0]) > 0.5


def test_scan_anchor_of_pf6_is_p():
    xyz = np.array([[2.0, 2.0, 2.0], [0, 0, 0], [1.6, 0, 0], [-1.6, 0, 0], [0, 1.6, 0],
                    [0, -1.6, 0], [0, 0, 1.6], [0, 0, -1.6]])  # fmt: skip
    el = ["Li", "P"] + ["F"] * 6
    assert c.scan_anchor(el, xyz) == 1
    s = c.dimer_string(el, xyz, -1)
    assert s.splitlines()[0] == "1 1" and s.splitlines()[3] == "-1 1"


def test_interpolate_delta():
    assert c.interpolate_delta([-0.15, 0.0, 1.25], [-0.6, -0.5, -0.1], -0.25) == -0.6
    assert c.interpolate_delta([-0.15, 0.0, 1.25], [-0.6, -0.5, -0.1], 2.0) == -0.1
    assert c.interpolate_delta([0.0, -0.15, 1.25], [-0.5, -0.6, -0.1], 0.625) == pytest.approx(-0.3)


# --- the two charge choices of UnitcellMD#76, on the finished QM results ---------------------------
RESULTS = HERE / "results"


def r1_entry(sp: str) -> dict:
    import pol_r1_params as p

    free = {e: v["alpha_iso_au"] for e, v in json.loads((RESULTS / "r1_free_atoms.json").read_text())["atoms"].items()}
    return p.species_entry(sp, RESULTS, free, "mk", "snapshots", {})


def micro_e(entry: dict) -> int:
    """Σ q' of an entry in 10⁻⁶ e, exact: the file stores q' to 10⁻⁶ e per atom."""
    return sum(round(a["q_e"] * 1e6) for a in entry["atoms"])


@pytest.mark.parametrize("sp", c.TARGET_SPECIES)
def test_stored_charges_sum_to_the_formal_charge_exactly(sp):
    """Rounding atom by atom left DMC and EC at −1·10⁻⁶ e, VC at +1·10⁻⁶ and PF₆⁻ 3·10⁻⁶ e short,
    and the builder refuses a box whose net charge is not zero. Equivalent atoms stay equal."""
    e = r1_entry(sp)
    assert micro_e(e) == 1_000_000 * e["charge"]
    assert all(a["q_e"] == round(a["q_e"], 6) for a in e["atoms"])
    m = json.loads((RESULTS / f"r1_minima_{sp}.json").read_text())
    by_class: dict[int, set[float]] = {}
    for k, a in zip(c.topological_classes(m["elements"], m["bonds"]), e["atoms"], strict=True):
        by_class.setdefault(k, set()).add(a["q_e"])
    assert all(len(v) == 1 for v in by_class.values())


@pytest.mark.parametrize("sp", ["EC", "DMC", "EMC", "VC", "PF6"])
def test_the_rounding_correction_is_the_smallest_possible(sp):
    """No other charge set on the 10⁻⁶ e grid with the exact sum and equal equivalent atoms lies
    closer to the fit (Σ over atoms of the squared change). Checked over all sets within ±4 units per class."""
    import pol_r1_params as p

    m = json.loads((RESULTS / f"r1_minima_{sp}.json").read_text())
    fit = p.resp_for(m, p.charge_conformers(sp, m), "mk", sp not in p.UNRESTRAINED)
    q, cl = np.array(fit["charges"]) * 1e6, fit["classes"]
    stored = np.array([round(a["q_e"] * 1e6) for a in r1_entry(sp)["atoms"]])
    mult = np.bincount(cl)
    x = np.array([q[cl.index(k)] for k in range(len(mult))])
    # split the classes in two halves and join them on the sum: every combination, few operations
    half = len(mult) // 2

    def table(ks):
        best: dict[int, float] = {0: 0.0}
        for k in ks:
            new: dict[int, float] = {}
            for s, cost in best.items():
                for d in range(-4, 5):
                    v = round(x[k]) + d
                    t, w = s + int(mult[k]) * v, cost + mult[k] * (v - x[k]) ** 2
                    new[t] = min(w, new.get(t, math.inf))
            best = new
        return best

    a, b = table(range(half)), table(range(half, len(mult)))
    total = 1_000_000 * m["charge"]
    smallest = min(cost + b[total - s] for s, cost in a.items() if total - s in b)
    assert ((stored - q) ** 2).sum() == pytest.approx(smallest, abs=1e-6)
    assert np.abs(stored - q).max() < 3.0  # 10⁻⁶ e; PF₆⁻'s P takes the most


def test_round_charges_keeps_a_sum_that_is_already_right():
    assert c.round_charges([0.25, -0.5, 0.25], [0, 1, 0], 0) == [0.25, -0.5, 0.25]


def test_round_charges_moves_the_atom_that_costs_least():
    # nearest: 1, 1, −1 (·10⁻⁶ e), sum +1; the second atom is the cheapest to lower (0.55 → 0)
    assert c.round_charges([0.60e-6, 0.55e-6, -1.15e-6], [0, 1, 2], 0) == [1e-6, 0.0, -1e-6]


def test_round_charges_refuses_what_symmetry_forbids():
    """Two equivalent atoms cannot carry an odd number of 10⁻⁶ e: an error, never a wrong sum."""
    with pytest.raises(ValueError, match="cannot"):
        c.round_charges([0.5, 0.5], [0, 0], 1.000001)
    with pytest.raises(ValueError, match="differ"):
        c.round_charges([0.5, 0.4, -0.9], [0, 0, 1], 0)
    with pytest.raises(ValueError, match="sum"):
        c.round_charges([0.5, 0.4], [0, 1], 0)  # not a rounding error: the fit itself is off


def test_unrestrained_two_stage_resp_recovers_point_charges():
    """With restrained=False no charge is pulled towards zero: exact data give back the charges."""
    q_true = np.array([0.9, -0.6, -0.4, 0.2, 0.2, -0.4, 0.025, 0.025, 0.025, 0.025])
    pts = c.mk_points(EC_XYZ, [c.MK_RADII_ANGSTROM[e] for e in EC_EL])
    esp = esp_of(EC_XYZ, pts, q_true)
    free = c.resp_two_stage(EC_EL, EC_BONDS, [EC_XYZ], [pts], [esp], 0.0, restrained=False)
    assert np.max(np.abs(np.array(free["charges"]) - q_true)) < 1e-6
    held = c.resp_two_stage(EC_EL, EC_BONDS, [EC_XYZ], [pts], [esp], 0.0)
    assert np.max(np.abs(np.array(held["charges"]) - q_true)) > 1e-4


def test_pf6_charges_are_the_plain_esp_fit():
    """P +1.139, F −0.357 e (polarizability.md §4): one free charge, the restraint is off."""
    e = r1_entry("PF6")
    q = {a["element"]: a["q_e"] for a in e["atoms"]}
    assert q["P"] == pytest.approx(1.139, abs=1e-3) and q["F"] == pytest.approx(-0.357, abs=1e-3)
    assert micro_e(e) == -1_000_000
    assert e["resp"]["restrained"] is False
    m = json.loads((RESULTS / "r1_minima_PF6.json").read_text())
    import pol_r1_params as p

    held = p.resp_for(m, [m["lowest"]], "mk")
    assert max(held["esp_rms_au"]) > 1.8 * max(e["resp"]["esp_rms_au"])


def test_emc_charges_are_the_joint_fit_of_the_two_low_minima():
    """The joint charges lie between the two single fits; the carbonates keep the restraint."""
    import pol_r1_params as p

    e = r1_entry("EMC")
    assert e["resp"]["conformers"] == ["cc-g", "cc-t"] and e["resp"]["restrained"] is True
    m = json.loads((RESULTS / "r1_minima_EMC.json").read_text())
    single = [np.array(p.resp_for(m, [n], "mk")["charges"]) for n in ("cc-g", "cc-t")]
    joint = np.array([a["q_e"] for a in e["atoms"]])
    co = max(range(len(joint)), key=lambda i: joint[i])  # the carbonyl C
    assert min(s[co] for s in single) < joint[co] < max(s[co] for s in single)
    assert micro_e(e) == 0
    assert len(r1_entry("EC")["resp"]["conformers"]) == 1


def test_a_missing_charge_conformer_is_an_error():
    import pol_r1_params as p

    with pytest.raises(SystemExit):
        p.charge_conformers("EMC", {"lowest": "cc-g", "unique": ["cc-g"]})
