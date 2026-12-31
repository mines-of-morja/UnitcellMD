"""Tests of fit_li_pairs.py (oracle venv; fast, no QM).

All charges and LJ values below are test inputs that make the algebra checkable, not parameters of
any model. The QM curves are the committed tools/qm/results files, used for their geometries.
"""

from __future__ import annotations

import dataclasses
import itertools
import json
import math
import os
import sys
from decimal import ROUND_HALF_UP, Decimal
from pathlib import Path

import numpy as np
import pytest

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent / "oracle"))
import fit_li_pairs as f

QM = HERE.parent / "qm" / "results"
K_E = f.COULOMB_KJMOL_NM
KCAL = f.KCAL_IN_KJ

# test inputs (not parameters): σ nm, ε kJ/mol per element role
TEST_LJ = {"C": (0.35, 0.30), "Oc": (0.30, 0.70), "Oe": (0.30, 0.60), "H": (0.25, 0.10),
           "P": (0.37, 0.80), "F": (0.29, 0.25), "Li": (0.20, 0.10)}  # fmt: skip
TEST_Q = {"C": 0.10, "Cc": 0.90, "Oc": -0.60, "Oe": -0.40, "P": 1.20, "F": -0.20}


def roles(elements, bonds):
    deg = bonds.sum(axis=1)
    out = []
    for i, e in enumerate(elements):
        if e == "O":
            out.append("Oc" if deg[i] == 1 else "Oe")
        elif e == "C":
            n_o = sum(elements[j] == "O" for j in np.flatnonzero(bonds[i]))
            out.append("Cc" if n_o == 3 else "C")
        else:
            out.append(e)
    return out


def write_package(path: Path, partners: dict, li_charge: float = 1.0, overrides=(),
                  positions=None) -> Path:  # fmt: skip
    """A spec-0.1 package of Li⁺ and the given partner molecules (test values only).

    partners: name -> (elements, bonds matrix, charges or None); types are name.role, the LJ of the
    role from TEST_LJ. A charged partner gets its role charges scaled to li_charge × its sign.
    """
    atom_types = {"Li.Li": {"sigma_nm": TEST_LJ["Li"][0], "epsilon_kjmol": TEST_LJ["Li"][1]}}
    mtypes = {"Li": {"atoms": [{"name": "Li", "element": "Li", "type": "Li.Li", "mass_amu": 6.94,
                                "charge_e": li_charge}], "bonds": []}}  # fmt: skip
    for name, (el, bonds, charges) in partners.items():
        rl = roles(el, bonds)
        if charges is None:
            charges = np.array([TEST_Q.get(r, 0.0) for r in rl])
            h = np.array([e == "H" for e in el])
            if h.any():
                charges[h] = -charges[~h].sum() / h.sum()
        atoms = []
        for k, (e, r, q) in enumerate(zip(el, rl, charges, strict=True)):
            t = f"{name}.{r}"
            lj = TEST_LJ["C" if r == "Cc" else r]
            atom_types[t] = {"sigma_nm": lj[0], "epsilon_kjmol": lj[1]}
            atoms.append({"name": f"{e}{k}", "element": e, "type": t, "charge_e": float(q),
                          "mass_amu": {"H": 1.008, "C": 12.011, "O": 15.999, "F": 18.998,
                                       "P": 30.974}[e]})  # fmt: skip
        bl = [{"atoms": [int(i), int(j)], "form": "harmonic",
               "params": {"r0_nm": 0.12, "k_kjmol_nm2": 1.0e5}}
              for i, j in zip(*np.nonzero(np.triu(bonds)), strict=True)]  # fmt: skip
        mtypes[name] = {"atoms": atoms, "bonds": bl}
    comps = [{"molecule_type": k, "count": 1} for k in mtypes]
    n = sum(len(m["atoms"]) for m in mtypes.values())
    doc = {
        "format": "ucmd-system", "spec_version": "0.1.2", "name": "test", "units": {},
        "atom_count": n, "cell_nm": None, "periodicity": "none", "components": comps,
        "molecule_types": mtypes,
        "forcefield": {"name": "test", "combination_rule": "geometric", "atom_types": atom_types,
                       "scale_14_lj": 0.5, "scale_14_coulomb": 0.5,
                       "pair_overrides": [{"types": list(t), "sigma_nm": s, "epsilon_kjmol": e}
                                          for t, s, e in overrides]},
    }  # fmt: skip
    path.mkdir(parents=True, exist_ok=True)
    (path / "system.json").write_text(json.dumps(doc))
    np.save(path / "positions.npy", np.zeros((n, 3)) if positions is None else positions)
    return path


def partner_of(curve: f.Curve, charges=None):
    return curve.elements, f.perceive_bonds(curve.elements, curve.partner_nm), charges


def synthetic(curve: f.Curve, model: f.Model, form: str, coef, q: float) -> f.Curve:
    """The curve with E_QM replaced by the model itself at the given coefficients and charge."""
    e = model.e_rest(curve.li_nm, q) + f.fixed_offset(model, form, curve.li_nm, q)
    e = e + f.columns(model, form, curve.li_nm)[1] @ np.asarray(coef, float)
    return dataclasses.replace(curve, e_mp2cbs_kcalmol=e / KCAL,
                               delta_kcalmol=np.zeros_like(e))  # fmt: skip


@pytest.fixture(scope="module")
def ec_curve():
    return f.load_curve(QM / "r1_li_scan_EC.json")


@pytest.fixture()
def ec_model(tmp_path, ec_curve):
    pkg = f.load_package_ff(write_package(tmp_path / "ec.ucsys", {"EC": partner_of(ec_curve)}))
    return f.FixedChargeModel(pkg, ec_curve, alpha_A3=np.linspace(0.3, 1.5, 10))


# --- solver -------------------------------------------------------------------------------------------


def test_nnls_is_the_exact_constrained_minimum():
    """Against every active set: the best feasible unconstrained sub-solution is the optimum."""
    rng = np.random.default_rng(20261230)
    for _ in range(50):
        a = rng.normal(size=(15, 4))
        b = rng.normal(size=15)
        x = f.nnls(a, b)
        assert (x >= 0).all()
        best = math.inf
        for k in range(5):
            for s in itertools.combinations(range(4), k):
                z = np.zeros(4)
                if s:
                    z[list(s)] = np.linalg.lstsq(a[:, list(s)], b, rcond=None)[0]
                if (z >= -1e-12).all():
                    best = min(best, float(np.sum((a @ z - b) ** 2)))
        assert np.sum((a @ x - b) ** 2) == pytest.approx(best, rel=1e-10, abs=1e-12)


# --- curves -------------------------------------------------------------------------------------------


def test_curve_target_and_delta_interpolation(ec_curve):
    c = ec_curve
    assert len(c.r_angstrom) == 10 and c.offsets_angstrom[c.i0] == 0.0
    assert [k[0] - c.r_angstrom[c.i0] for k in c.delta_knots] == pytest.approx([-0.15, 0, 1.25])
    # cbs-cv at the minimum: mp2cbs-cv + δ (POL-R1 §3.2 table: −52.64)
    assert c.e_qm_kcalmol[c.i0] == pytest.approx(-52.1719 - 0.4708, abs=1e-9)
    # +2.00 Å lies beyond the last knot: δ held constant
    assert c.delta_kcalmol[-1] == pytest.approx(-0.1026, abs=1e-12)
    (h,) = c.heldout_delta
    interp = -0.4708 + (0.45 / 1.25) * (-0.1026 + 0.4708)
    assert h["interpolated_kcalmol"] == pytest.approx(interp, abs=1e-9)
    assert h["difference_kcalmol"] == pytest.approx(interp + 0.2556, abs=1e-9) and h["pass_0p1"]
    every = f.load_curve(QM / "r1_li_scan_EC.json", delta_knots="all")
    assert len(every.delta_knots) == 4 and every.heldout_delta == []
    i = int(np.flatnonzero(np.isclose(every.offsets_angstrom, 0.45))[0])
    assert every.delta_kcalmol[i] == pytest.approx(-0.2556, abs=1e-12)


def test_l4_references_are_the_design_values():
    e = {s: f.load_curve(QM / f"r1_li_scan_{s}.json") for s in ("EC", "EMC", "DMC")}
    e0 = {s: c.e_qm_kcalmol[c.i0] for s, c in e.items()}
    assert round(e0["EC"] - e0["DMC"], 2) == -7.12 and round(e0["EC"] - e0["EMC"], 2) == -6.29


def test_curve_line_and_anchor():
    for s in ("EC", "EMC", "DMC", "VC", "PF6FACE"):
        c = f.load_curve(QM / f"r1_li_scan_{s}.json")
        assert np.allclose(c.li_at(c.r_angstrom), c.li_nm, atol=1e-9)
        assert c.elements[c.anchor] == ("P" if s == "PF6FACE" else "O")


def test_geometry_mappings_follow_the_symmetry(ec_curve):
    m = json.loads((QM / "r1_minima_EC.json").read_text())
    maps = f.geometry_mappings(m["elements"], m["bonds"], ec_curve.elements, ec_curve.partner_nm)
    assert len(maps) == 8  # ring flip × the two H of each CH₂
    for mp in maps:
        assert [ec_curve.elements[q] for q in mp] == m["elements"]
    assert f.geometry_mappings(m["elements"], m["bonds"][:-1], ec_curve.elements,
                               ec_curve.partner_nm) == []  # fmt: skip


# --- the force-field side against OpenMM ------------------------------------------------------------


@pytest.mark.parametrize("override", [False, True])
def test_fixed_charge_e_int_against_openmm(tmp_path, ec_curve, override):
    """Closed-form E_int at the QM geometry = OpenMM's E(complex) − E(partner) − E(Li⁺)."""
    oracle = pytest.importorskip("oracle")
    import openmm as mm

    ov = [(("Li.Li", "EC.Oc"), 0.17, 12.0)] if override else []
    k = 2
    pos = np.vstack([ec_curve.li_nm[k], ec_curve.partner_nm])
    path = write_package(tmp_path / "p.ucsys", {"EC": partner_of(ec_curve)}, overrides=ov,
                         positions=pos)  # fmt: skip
    top = oracle.load_topology(path)

    def energy(t, x):
        ctx = mm.Context(oracle.molecular_system(t), mm.VerletIntegrator(0.001),
                         mm.Platform.getPlatformByName("Reference"))  # fmt: skip
        ctx.setPositions(x)
        e = ctx.getState(getEnergy=True).getPotentialEnergy()
        return e.value_in_unit(mm.unit.kilojoule_per_mole)

    far = pos.copy()
    far[0] = [1.0e4, 0.0, 0.0]
    e_int = energy(top, pos) - energy(top, far)
    model = f.FixedChargeModel(f.load_package_ff(path), ec_curve)
    mine = model.e_rest(pos[:1], 1.0) + model.e_lj_pair_package(pos[:1])
    assert mine[0] == pytest.approx(e_int, abs=1e-6)
    assert model.pair_type == "EC.Oc"


@pytest.mark.parametrize("form", f.FORMS)
def test_openmm_pair_force_is_the_fitted_term(tmp_path, ec_curve, form):
    """The CustomBondForce used for the clusters adds exactly E_pair − the package's pair LJ."""
    oracle = pytest.importorskip("oracle")
    import openmm as mm

    k, q = 3, 0.75
    pos = np.vstack([ec_curve.li_nm[k], ec_curve.partner_nm])
    path = write_package(tmp_path / "p.ucsys", {"EC": partner_of(ec_curve)}, positions=pos)
    top = oracle.load_topology(path)
    top = dataclasses.replace(top, charges_e=np.r_[q, top.charges_e[1:]])
    model = f.FixedChargeModel(
        f.load_package_ff(path), ec_curve, alpha_A3=np.linspace(0.3, 1.5, 10)
    )
    coef = TRUE[form]
    terms = f.template_pair_terms(model, form, coef, q)

    def energy(x, with_term):
        sysm = oracle.molecular_system(top)
        if with_term:
            sysm.addForce(f.pair_force(0, list(range(1, 11)), terms))
        ctx = mm.Context(
            sysm, mm.VerletIntegrator(0.001), mm.Platform.getPlatformByName("Reference")
        )
        ctx.setPositions(x)
        return (
            ctx.getState(getEnergy=True)
            .getPotentialEnergy()
            .value_in_unit(mm.unit.kilojoule_per_mole)
        )

    far = pos.copy()
    far[0] = [1.0e4, 0.0, 0.0]
    e_int = energy(pos, True) - energy(far, True)
    li = pos[:1]
    mine = (model.e_rest(li, q) + f.fixed_offset(model, form, li, q)
            + f.columns(model, form, li)[1] @ np.array(coef))  # fmt: skip
    assert e_int == pytest.approx(mine[0], abs=1e-6)


def test_ion_partner_charges_move_with_li(tmp_path):
    c = f.load_curve(QM / "r1_li_scan_PF6FACE.json")
    el, b, _ = partner_of(c)
    q = np.where(np.array(el) == "P", 1.005, -0.2925)  # net −0.75, as an M1-like package
    model = f.FixedChargeModel(
        f.load_package_ff(write_package(tmp_path / "pf6.ucsys", {"PF6": (el, b, q)}, 0.75)), c
    )
    assert model.partner_charges(1.0).sum() == pytest.approx(-1.0, abs=1e-12)
    assert model.partner_charges(0.75) == pytest.approx(q)
    r = np.linalg.norm(c.partner_nm - c.li_nm[0], axis=1)
    assert model.e_elec(c.li_nm[:1], 1.0)[0] == pytest.approx(K_E * (q / 0.75 / r).sum())
    assert model.pair_type == "PF6.F" and len(model.pair_atoms) == 6


# --- synthetic recovery -------------------------------------------------------------------------------

TRUE = {"12-6": [4 * 9.0 * 0.17**12, 4 * 9.0 * 0.17**6],
        "12-6-4": [4 * 5.0 * 0.18**12, 4 * 5.0 * 0.18**6, 2.0e-3],
        "12-6-4alpha": [4 * 5.0 * 0.18**12, 4 * 5.0 * 0.18**6, 30.0],
        "12-6-4uniform": [4 * 5.0 * 0.18**12, 4 * 5.0 * 0.18**6, 1.0e-3],
        "12-6-bracket": [4 * 7.0 * 0.175**12, 4 * 7.0 * 0.175**6]}  # fmt: skip


@pytest.mark.parametrize("form", f.FORMS)
@pytest.mark.parametrize("q", [1.0, 0.75])
def test_synthetic_recovery(ec_model, ec_curve, form, q):
    """A curve made by the model itself is recovered to 1e-6 relative (POL-R1 §3.4)."""
    ec_model.curve = synthetic(ec_curve, ec_model, form, TRUE[form], q)
    case = f.fit_case({"EC": ec_model}, form, "i", q, "P", ["EC"], f.Bands())
    fit = case["curves"]["EC"]["fit"]
    got = np.array(list(fit["coefficients"].values()))
    assert got == pytest.approx(np.array(TRUE[form]), rel=1e-6)
    a, b = TRUE[form][:2]
    assert fit["sigma_nm"] == pytest.approx((a / b) ** (1 / 6), rel=1e-6)
    assert fit["epsilon_kjmol"] == pytest.approx(b * b / (4 * a), rel=1e-6)
    ev = case["curves"]["EC"]
    assert ev["max_abs_z"] < 1e-6 and ev["L1"] and ev["L2"]


def test_shared_variant_recovers_one_set_and_holds_out(tmp_path):
    curves = {s: f.load_curve(QM / f"r1_li_scan_{s}.json") for s in ("EC", "DMC", "VC")}
    path = write_package(tmp_path / "s.ucsys", {s: partner_of(c) for s, c in curves.items()})
    pkg = f.load_package_ff(path)
    models = {}
    for s, c in curves.items():
        m = f.FixedChargeModel(pkg, c)
        m.curve = synthetic(c, m, "12-6", TRUE["12-6"], 1.0)
        models[s] = m
    case = f.fit_case(models, "12-6", "i", 1.0, "S", ["EC", "DMC"], f.Bands())
    got = np.array(list(case["fit"]["coefficients"].values()))
    assert got == pytest.approx(np.array(TRUE["12-6"]), rel=1e-6)
    assert case["curves"]["VC"]["role"] == "held out" and case["curves"]["VC"]["max_abs_z"] < 1e-6


# --- targets ------------------------------------------------------------------------------------------


@pytest.mark.parametrize("form", ["12-6", "12-6-4", "12-6-4uniform"])
def test_target_ii_at_zeta_is_target_i_at_full_charge(ec_model, form):
    """E_elec does not depend on θ: (ii) at ζ fits and scores exactly as (i) at q = 1."""
    a = f.fit_case({"EC": ec_model}, form, "ii", 0.75, "P", ["EC"], f.Bands())["curves"]["EC"]
    b = f.fit_case({"EC": ec_model}, form, "i", 1.0, "P", ["EC"], f.Bands())["curves"]["EC"]
    assert a["residual_kcalmol"] == pytest.approx(b["residual_kcalmol"], abs=1e-9)
    assert a["ff_min_offset_angstrom"] == b["ff_min_offset_angstrom"]
    assert list(a["fit"]["coefficients"].values()) == pytest.approx(
        list(b["fit"]["coefficients"].values()), rel=1e-9
    )
    c = f.fit_case({"EC": ec_model}, form, "i", 0.75, "P", ["EC"], f.Bands())["curves"]["EC"]
    assert c["weighted_rms"] != pytest.approx(b["weighted_rms"], rel=1e-3)


# --- bands --------------------------------------------------------------------------------------------


def test_weights_are_gate_2s_band():
    b = f.Bands().weight(np.array([-10.0, -25.0, -50.0, 3.0]))
    assert b == pytest.approx([0.5, 0.5, 1.0, 0.5])


def test_l1_l2_from_set_residuals(ec_model, ec_curve):
    ec_model.curve = synthetic(ec_curve, ec_model, "12-6", TRUE["12-6"], 1.0)
    p = f.prepare(ec_model, "12-6", "i", 1.0, f.Bands())
    z = np.full(len(p.b_kcalmol), 0.97)
    z[ec_model.curve.i0] = -0.95
    for zz, l1, l2 in ((z, True, True), (z * 1.06, False, False)):
        p2 = dataclasses.replace(p, target_kjmol=p.target_kjmol - zz * p.b_kcalmol * KCAL)
        ev = f.evaluate(p2, "12-6", "i", np.array(TRUE["12-6"]), f.Bands())
        assert ev["weighted_rms"] == pytest.approx(np.sqrt(np.mean(zz**2)), abs=1e-4)
        assert ev["L1"] is l1 and ev["L2"] is l2
    zmax = np.zeros(len(p.b_kcalmol))
    zmax[0] = 2.05  # RMS < 1, but one point beyond 2 b: L2 fails
    p3 = dataclasses.replace(p, target_kjmol=p.target_kjmol - zmax * p.b_kcalmol * KCAL)
    ev = f.evaluate(p3, "12-6", "i", np.array(TRUE["12-6"]), f.Bands())
    assert ev["weighted_rms"] < 1 and ev["max_abs_z"] == pytest.approx(2.05) and not ev["L2"]


def one_atom_curve(r0: float) -> f.Curve:
    """A single uncharged O partner, Li⁺ on the x axis; points around r0 (Å)."""
    off = np.array([-0.25, -0.1, 0.0, 0.1, 0.25, 0.5, 1.0])
    r = r0 + off
    return f.Curve(system="X", source="test", sha256="", elements=["O"],
                   partner_nm=np.zeros((1, 3)), anchor=0, partner_charge=0,
                   li_nm=np.column_stack([r * 0.1, 0 * r, 0 * r]), offsets_angstrom=off,
                   r_angstrom=r, e_mp2cbs_kcalmol=-np.ones_like(r), delta_kcalmol=0 * r,
                   delta_knots=[], heldout_delta=[], i0=2)  # fmt: skip


@pytest.mark.parametrize(("shift", "ok"), [(0.02, True), (-0.029, True), (0.04, False)])
def test_l3_minimum_along_the_line(tmp_path, shift, ok):
    coef = np.array(TRUE["12-6"])
    rstar = (2 * coef[0] / coef[1]) ** (1 / 6) * 10  # Å, the 12-6 minimum
    c = one_atom_curve(rstar + shift)
    pkg = f.load_package_ff(
        write_package(tmp_path / "x.ucsys", {"X": (["O"], np.zeros((1, 1), bool), np.zeros(1))})
    )
    m = f.FixedChargeModel(pkg, c)
    p = f.prepare(m, "12-6", "i", 1.0, f.Bands())
    ev = f.evaluate(p, "12-6", "i", coef, f.Bands())
    assert ev["ff_min_offset_angstrom"] == pytest.approx(-shift, abs=2e-4)
    assert ev["L3"] is ok


def test_l4_pairs():
    res = {"EC": {"residual_at_min_kcalmol": 0.3}, "DMC": {"residual_at_min_kcalmol": -0.1},
           "EMC": {"residual_at_min_kcalmol": -0.35}}  # fmt: skip
    out = {x["pair"]: x for x in f.l4(res, f.Bands())}
    assert out["EC - DMC"]["pass"] and out["EC - DMC"]["error_kcalmol"] == pytest.approx(0.4)
    assert out["EC - EMC"]["pass"] is False
    assert out["PC - EC"]["pass"] is None and out["VC - EC"]["pass"] is None


# --- refusals -----------------------------------------------------------------------------------------


@pytest.mark.parametrize("form", sorted(f.C4_FORMS))
@pytest.mark.parametrize("where", ["li", "partner"])
def test_c4_with_drude_is_refused(ec_model, form, where):
    """Drude and C4 on the same pair would count induction twice."""
    if where == "li":
        ec_model.polarizable_li = True
    else:
        ec_model.polarizable = np.ones(len(ec_model.curve.elements), dtype=bool)
    with pytest.raises(f.Refused, match="twice"):
        f.prepare(ec_model, form, "i", 1.0, f.Bands())
    f.prepare(ec_model, "12-6", "i", 1.0, f.Bands())  # the 12-6 override stays allowed (R1)
    with pytest.raises(f.Refused, match="±1"):
        f.prepare(ec_model, "12-6", "i", 0.75, f.Bands())


def test_target_iii_needs_c4_and_full_charge(ec_model):
    with pytest.raises(f.Refused, match="needs a form with C4"):
        f.prepare(ec_model, "12-6", "iii", 1.0, f.Bands())
    with pytest.raises(f.Refused, match="q_run must be 1"):
        f.prepare(ec_model, "12-6-4", "iii", 0.75, f.Bands())
    f.prepare(ec_model, "12-6-4", "iii", 1.0, f.Bands())


def test_alpha_forms_need_alpha(ec_model):
    ec_model.alpha_nm3 = None
    with pytest.raises(f.Refused, match="atomic α"):
        f.prepare(ec_model, "12-6-4alpha", "i", 1.0, f.Bands())


# --- proposal D's preview table (needs the M1 package; data outside git) ----------------------------

# D (2026-12-22), §3 "Preview of step 0": weighted RMS / max |ΔE|/b, M1 charges, one fit per solvent
PREVIEW = {
    ("12-6", 1.0): [(6.7, 11), (5.3, 9.2), (5.3, 9.3), (6.3, 10)],
    ("12-6-4", 1.0): [(4.9, 7.9), (4.0, 6.4), (4.0, 6.5), (4.4, 6.7)],
    ("12-6-4uniform", 1.0): [(4.2, 6.3), (2.9, 4.3), (3.0, 4.5), (3.7, 5.5)],
    ("12-6", 0.75): [(10.9, 19), (8.9, 15), (9.0, 15), (10.2, 17)],
    ("12-6-4", 0.75): [(8.0, 14), (6.3, 10), (6.3, 10), (7.2, 12)],
    ("12-6-4uniform", 0.75): [(6.6, 11), (4.1, 6.0), (4.3, 6.5), (6.0, 9.5)],
}
M1_PACKAGE = os.environ.get("UCMD_M1_PACKAGE")  # e.g. the M1 study's gruber_vc_T0.ucsys


def preview_round(x: float, sig: bool) -> float:
    """D's rounding: a two-decimal print, then (half up) one decimal, or two significant digits."""
    y = Decimal(f"{x:.2f}")
    q = Decimal(1) if sig and y >= 10 else Decimal("0.1")
    return float(y.quantize(q, rounding=ROUND_HALF_UP))


@pytest.mark.skipif(M1_PACKAGE is None, reason="set UCMD_M1_PACKAGE to the M1 package (not in git)")
def test_reproduces_preview_table():
    """D's preview, every cell to its printed digits. D used the held-out δ points as knots too."""
    pkg = f.load_package_ff(Path(M1_PACKAGE))
    models = {s: f.FixedChargeModel(pkg, f.load_curve(QM / f"r1_li_scan_{s}.json",
                                                      delta_knots="all"))
              for s in ("EC", "EMC", "DMC", "VC")}  # fmt: skip
    for (form, q), row in PREVIEW.items():
        case = f.fit_case(models, form, "i", q, "P", [], f.Bands())
        for s, (rms, mx) in zip(("EC", "EMC", "DMC", "VC"), row, strict=True):
            ev = case["curves"][s]
            got = (preview_round(ev["weighted_rms"], False), preview_round(ev["max_abs_z"], True))
            assert got == (rms, mx), (form, q, s, ev["weighted_rms"], ev["max_abs_z"])
            assert not ev["L2"]  # D: every form fails L2


# --- the Drude model (R1) ---------------------------------------------------------------------------


def write_params(path: Path, name: str, elements, charges, alpha_A3, alpha_li_A3: float) -> Path:
    """A POL-R1-format parameter file (test values; names as write_package gives them)."""
    atoms = [{"name": f"{e}{k}", "element": e, "q_e": float(q), "alpha_A3": float(a),
              "alpha_lumped_A3": float(a)}
             for k, (e, q, a) in enumerate(zip(elements, charges, alpha_A3, strict=True))]  # fmt: skip
    li = [{"name": "Li", "element": "Li", "q_e": 1.0, "alpha_A3": alpha_li_A3,
           "alpha_lumped_A3": alpha_li_A3}]  # fmt: skip
    path.write_text(json.dumps({"species": {name: {"atoms": atoms}, "Li": {"atoms": li}}}))
    return path


def test_drude_induction_of_one_atom_at_long_range(tmp_path):
    """One uncharged polarizable atom: E_int → −½ k_e α q²/r⁴ (the pair LJ is not in E_rest)."""
    pytest.importorskip("oracle")
    c = one_atom_curve(9.0)
    pkg = write_package(tmp_path / "x.ucsys", {"X": (["O"], np.zeros((1, 1), bool), np.zeros(1))})
    alpha = 1.2  # Å³, test value
    prm = json.loads(
        write_params(tmp_path / "p.json", "X", ["O"], [0.0], [alpha], 0.03).read_text()
    )
    m = f.DrudeModel(pkg, c, prm, li_lj=(0.15, 0.7))
    r = c.r_angstrom * 0.1
    want = -0.5 * K_E * alpha * 1e-3 / r**4
    assert m.e_rest(c.li_nm, 1.0) == pytest.approx(want, rel=2e-3)
    assert m.polarizable_li and m.polarizable.all()


@pytest.fixture()
def ec_drude(tmp_path, ec_curve):
    pytest.importorskip("oracle")
    el, b, _ = partner_of(ec_curve)
    path = write_package(tmp_path / "ec.ucsys", {"EC": (el, b, None)})
    q = [a["charge_e"] for a in json.loads((path / "system.json").read_text())
         ["molecule_types"]["EC"]["atoms"]]  # fmt: skip
    alpha = [0.0 if e == "H" else 0.9 for e in el]
    prm = json.loads(write_params(tmp_path / "p.json", "EC", el, q, alpha, 0.03).read_text())
    return f.DrudeModel(path, ec_curve, prm, li_lj=(0.15, 0.7))


def test_drude_relaxation_does_not_see_the_pair_term(ec_drude, ec_curve):
    """E_FF = E_rest + E_pair exactly: the fitted LJ acts on fixed cores only."""
    import openmm as mm

    coef = np.array(TRUE["12-6"])
    m = ec_drude
    k = 4
    full = m._cplx.system.__copy__()
    pair = [m.partner[a] for a, j in enumerate(m.template_to_qm) if j in set(m.pair_atoms)]
    full.addForce(f.pair_force(m.li, pair, np.array([[coef[0], coef[1], 0.0]] * len(pair))))
    x = m._base.copy()
    x[m.li] = ec_curve.li_nm[k]
    pos = m._lbd.initial_positions(m._cplx, x)
    ctx = f._context(full, pos)
    mm.LocalEnergyMinimizer.minimize(ctx, 1e-6, 0)
    e_full = f._energy(ctx) - m.e_alone
    mine = (
        m.e_rest(ec_curve.li_nm[k : k + 1], 1.0)
        + f.columns(m, "12-6", ec_curve.li_nm[k : k + 1])[1] @ coef
    )
    assert e_full == pytest.approx(mine[0], abs=1e-4)
    # the induction is there: the Drude E_elec is below the fixed-charge Coulomb of the same q'
    fixed = (
        K_E * (m.q_prime / np.linalg.norm(ec_curve.partner_nm - ec_curve.li_nm[k], axis=1)).sum()
    )
    assert m.e_elec(ec_curve.li_nm[k : k + 1], 1.0)[0] < fixed - 1.0


def test_without_self_polarization_the_induction_does_not_see_q(tmp_path, ec_curve):
    """self_polarization=False: beyond Coulomb and LJ, E_int does not depend on q′ (Li⁺ unpolarizable here), so
    no dipole is induced by the partner's own charges. In R1's form (True) it does depend on q′."""
    pytest.importorskip("oracle")
    el, b, _ = partner_of(ec_curve)
    path = write_package(tmp_path / "ec.ucsys", {"EC": (el, b, None)})
    q = np.array([a["charge_e"] for a in json.loads((path / "system.json").read_text())
                  ["molecule_types"]["EC"]["atoms"]])  # fmt: skip
    alpha = [0.0 if e == "H" else 0.9 for e in el]
    li = ec_curve.li_nm[[0, 3, 9]]
    r = np.linalg.norm(li[:, None] - ec_curve.partner_nm[None], axis=2)
    induction = {}
    for own in (False, True):
        for scale in (1.0, 2.0):
            prm = json.loads(write_params(tmp_path / "p.json", "EC", el, scale * q, alpha, 1e-9).read_text())  # fmt: skip
            m = f.DrudeModel(path, ec_curve, prm, li_lj=(0.15, 0.7), self_polarization=own)
            assert m.describe()["self_polarization"] is own
            coulomb = K_E * (m.q_prime[None] / r).sum(axis=1)
            induction[own, scale] = m.e_rest(li, 1.0) - m.e_lj_rest(li) - coulomb
    assert induction[False, 1.0] == pytest.approx(induction[False, 2.0], abs=1e-4)
    assert (induction[False, 1.0] < 0).all()
    assert (np.abs(induction[True, 1.0] - induction[True, 2.0]) > 0.5).all()


def test_without_self_polarization_needs_the_screened_reading(tmp_path, ec_curve):
    with pytest.raises(ValueError, match="screened"):
        f.DrudeModel(tmp_path, ec_curve, {}, li_lj=(0.15, 0.7), exclusion="exclude",
                     self_polarization=False)  # fmt: skip


@pytest.mark.parametrize("form", sorted(f.C4_FORMS))
def test_drude_model_refuses_c4(ec_drude, form):
    with pytest.raises(f.Refused, match="twice"):
        f.prepare(ec_drude, form, "i", 1.0, f.Bands())
    with pytest.raises(f.Refused, match="±1"):
        f.prepare(ec_drude, "12-6", "i", 0.75, f.Bands())
    with pytest.raises(f.Refused):
        f.prepare(ec_drude, form, "iii", 1.0, f.Bands())
