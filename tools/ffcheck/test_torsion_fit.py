"""Tests of torsion_fit.py (oracle venv; synthetic data, no QM).

tools/oracle/.venv/bin/python -m pytest tools/ffcheck/test_torsion_fit.py

The V_n below are test numbers, not parameters. Synthetic "QM" energies are what the true model gives at
the protocol's own geometries: the background turned rigidly to each grid value (the "QM geometry"),
then, for geometry = "mm-relaxed", relaxed with the true torsions under the restraints the fit uses.
"""

from __future__ import annotations

import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pytest

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(ROOT / "tools/qm"))
import pol_r1_common as c
import torsion_fit as tf

EMC_PKG = ROOT / "tools/oracle/reference/molecules/EMC"
DMC_PKG = HERE / "fixtures/DMC"
EMC_SETS = {
    "EMC_OCOC_methyl": [["O02", "C00", "O03", "C04"]],
    "EMC_OCOC_ethyl": [["O02", "C00", "O01", "C05"]],
    "EMC_chi": [["C00", "O01", "C05", "C06"]],
}
EMC_SCANS = {"EMC-phi_me": ("O02", "C00", "O03", "C04"), "EMC-phi_et": ("O02", "C00", "O01", "C05"),
             "EMC-chi": ("C00", "O01", "C05", "C06")}  # fmt: skip
EMC_V = {
    "EMC_OCOC_methyl": (8.0, 25.0, -1.5),
    "EMC_OCOC_ethyl": (6.0, 22.0, 0.8),
    "EMC_chi": (-2.0, 3.0, 4.5),
}
GRID = tuple(float(x) for x in range(0, 181, 15))
GRID30 = tuple(float(x) for x in range(0, 181, 30))
# The tests' own convergence tolerance, tighter than the proposed 0.01 so that V can be checked to 1e-6.
# Not 1e-9: the restrained minimizations scatter the V of an iteration by a few 1e-9 kJ/mol (warm starts),
# so dv never fell below 1e-9 on EMC in 50 iterations (first run, 2026-12-30).
TIGHT = {"convergence_kjmol": 1e-7}


def background_nm(species: str, conformer: str) -> np.ndarray:
    doc = json.loads((ROOT / f"tools/qm/results/r1_minima_{species}.json").read_text())
    return np.array(doc["conformers"][conformer]["opt"]["xyz_angstrom"]) / 10.0


def synth(
    target, sets, scans, v_true, cfg, offsets=None, noise=0.0, rest=None, bg=None
) -> list[tf.Scan]:
    """Synthetic scans: E = E_rest + Σ V f(φ) of the true model at the protocol's geometry (+ offset)."""
    rest = rest or tf.FixedChargeRest(
        target, [tf.resolve(target.names, a) for qs in sets.values() for a in qs]
    )
    idx = {s: [tf.resolve(target.names, a) for a in qs] for s, qs in sets.items()}
    torsions = [
        (q, dict(zip(cfg.orders, v_true[s], strict=True))) for s, qs in idx.items() for q in qs
    ]
    restrained = list(dict.fromkeys(q for qs in idx.values() for q in qs))
    bg = (
        background_nm(target.molecule, "cc-g" if target.molecule == "EMC" else "cis-cis")
        if bg is None
        else bg
    )
    rng = np.random.default_rng(7)
    out = []
    for k, (name, (atoms, grid)) in enumerate(scans.items()):
        quad = tf.resolve(target.names, atoms)
        xs, es = [], []
        for val in grid:
            x0 = c.set_dihedral(bg, target.bonds, *quad, val)
            x = x0
            if cfg.geometry == "mm-relaxed":
                x = rest.relax(x0, [(q, tf.dihedral_rad(x0, q)) for q in restrained], torsions,
                               cfg.restraint_k_kjmol_rad2, cfg.minimizer_tolerance)  # fmt: skip
            e = rest.energy(x)
            for q, v in torsions:
                e += float(
                    tf.fourier_basis(tf.dihedral_rad(x, q), list(v)) @ np.array(list(v.values()))
                )
            xs.append(x0)
            es.append(e + (offsets or {}).get(name, 1000.0 * k) + noise * rng.standard_normal())
        out.append(tf.Scan(name, target.molecule, np.array(grid), np.array(xs), np.array(es),
                           {"file": f"{name}.json", "sha256": "0" * 64, "level": "synthetic", "smoke": False}))  # fmt: skip
    return out


def fitted(res: dict, name: str) -> np.ndarray:
    return np.array([res["sets"][name]["v_kjmol"][f"v{n}_kjmol"] for n in (1, 2, 3)])


def emc_fit(cfg, scans, target=None) -> dict:
    target = target or tf.load_target(EMC_PKG)
    return tf.fit([tf.make_problem(target, EMC_SETS, scans, cfg.restrain)], cfg)


def emc_scan_defs(grid=GRID) -> dict:
    return {k: (v, grid) for k, v in EMC_SCANS.items()}


def changed_package(tmp_path: Path, src: Path, change: str) -> Path:
    out = tmp_path / f"{src.name}_{change}"
    shutil.copytree(src, out)
    doc = json.loads((out / "system.json").read_text())
    if change == "coul14":
        doc["forcefield"]["scale_14_coulomb"] = 0.83
    elif change == "lj14":
        doc["forcefield"]["scale_14_lj"] = 0.7
    elif change == "charges":
        for a in doc["molecule_types"][doc["components"][0]["molecule_type"]]["atoms"]:
            a["charge_e"] *= 0.9
    (out / "system.json").write_text(json.dumps(doc))
    return out


# --- the basis and the removal rule -----------------------------------------------------------------
def test_opls_fourier_basis_closed_form() -> None:
    b = tf.fourier_basis(np.radians([0.0, 90.0, 180.0, 60.0]), (1, 2, 3, 4))
    want = [
        [1.0, 0.0, 1.0, 0.0],
        [0.5, 1.0, 0.5, 0.0],
        [0.0, 0.0, 0.0, 0.0],
        [0.75, 0.75, 0.0, 0.75],
    ]
    assert np.allclose(b, want, atol=1e-15)


def test_removal_rule_emc_and_dmc() -> None:
    """LigParGen's two heavy-ended terms per C-O bond and EMC's chi go; H-ended terms stay."""
    e = tf.load_target(EMC_PKG)
    q = [tf.resolve(e.names, a) for qs in EMC_SETS.values() for a in qs]
    got = {tuple(t["atoms"]) for t in tf.removed_terms(e.doc["molecule_types"]["EMC"], q)}
    assert got == {("C04", "O03", "C00", "O01"), ("C05", "O01", "C00", "O02"), ("C06", "C05", "O01", "C00"),
                   ("C04", "O03", "C00", "O02"), ("C05", "O01", "C00", "O03")}  # fmt: skip
    assert len(e.doc["molecule_types"]["EMC"]["dihedrals"]) == 19
    d = tf.load_target(DMC_PKG)
    qd = [
        tf.resolve(d.names, a) for a in (("O02", "C00", "O03", "C04"), ("O02", "C00", "O01", "C05"))
    ]
    assert len(tf.removed_terms(d.doc["molecule_types"]["DMC"], qd)) == 4
    rest = tf.FixedChargeRest(e, q)
    assert len(rest.top.rb) == 14 and not rest.top.periodic


# --- test 1: synthetic recovery ---------------------------------------------------------------------
def test_recovery_at_fixed_geometries() -> None:
    cfg = tf.load_config(geometry="qm")
    res = emc_fit(cfg, synth(tf.load_target(EMC_PKG), EMC_SETS, emc_scan_defs(), EMC_V, cfg))
    for s, v in EMC_V.items():
        assert np.max(np.abs(fitted(res, s) - v)) < 1e-6
    assert res["rmse_kjmol"]["all"] < 1e-6 and len(res["iterations"]) == 1


def test_recovery_with_mm_relaxation() -> None:
    cfg = tf.load_config(**TIGHT)
    res = emc_fit(cfg, synth(tf.load_target(EMC_PKG), EMC_SETS, emc_scan_defs(GRID30), EMC_V, cfg))
    for s, v in EMC_V.items():
        assert np.max(np.abs(fitted(res, s) - v)) < 1e-6
    assert res["rmse_kjmol"]["all"] < 1e-6
    assert 2 < len(res["iterations"]) < 20
    assert res["iterations"][-1]["max_restraint_deviation_deg"] < 0.05
    assert all(r["weight"] in (1.0, 0.5) for r in res["residuals"])
    assert {r["weight"] for r in res["residuals"]} == {1.0, 0.5}  # barriers above 25 kJ/mol exist


# --- test 2: a constant shift of E_QM ---------------------------------------------------------------
@pytest.mark.parametrize(("geometry", "tol"), [("qm", 1e-9), ("mm-relaxed", 1e-6)])
def test_constant_shift_leaves_v_unchanged(geometry: str, tol: float) -> None:
    """At fixed geometries the shift drops out of the least squares exactly (1e-9). With relaxation, the
    V of an iteration differ in the last digits, so the minimizer takes a different path, and the V
    agree to the precision of test 1 (1e-6); a first run asserted 1e-9 here too and found 2.9e-9."""
    cfg = tf.load_config(geometry=geometry)
    d = tf.load_target(DMC_PKG)
    sets = {"DMC_OCOC": [["O02", "C00", "O03", "C04"], ["O02", "C00", "O01", "C05"]]}
    scans = synth(d, sets, {"DMC-phi": (("O02", "C00", "O03", "C04"), GRID30)}, {"DMC_OCOC": (5.0, 20.0, 1.0)},
                  cfg, noise=1.0)  # fmt: skip
    a = tf.fit([tf.make_problem(d, sets, scans, cfg.restrain)], cfg)
    shifted = [
        tf.Scan(s.name, s.molecule, s.phi_deg, s.xyz_nm, s.e_qm_kjmol + 123456.7, s.source)
        for s in scans
    ]
    b = tf.fit([tf.make_problem(d, sets, shifted, cfg.restrain)], cfg)
    assert np.max(np.abs(fitted(a, "DMC_OCOC") - fitted(b, "DMC_OCOC"))) < tol
    assert a["rmse_kjmol"]["all"] > 0.1  # the noise is not absorbed: the test is not trivial


def test_shift_per_scan_moves_only_its_offset() -> None:
    cfg = tf.load_config(geometry="qm", full_below_kjmol=1e9)  # uniform weights
    e = tf.load_target(EMC_PKG)
    scans = synth(e, EMC_SETS, emc_scan_defs(GRID30), EMC_V, cfg, noise=0.3)
    a = emc_fit(cfg, scans, e)
    shift = {"EMC-phi_me": 10.0, "EMC-phi_et": -40.0, "EMC-chi": 7.5}
    moved = [
        tf.Scan(s.name, s.molecule, s.phi_deg, s.xyz_nm, s.e_qm_kjmol + shift[s.name], s.source)
        for s in scans
    ]
    b = emc_fit(cfg, moved, e)
    for s in EMC_SETS:
        assert np.max(np.abs(fitted(a, s) - fitted(b, s))) < 1e-9
    d_off = {k: b["offsets_kjmol"][k] - a["offsets_kjmol"][k] for k in shift}
    assert (
        len({round(d_off[k] - shift[k], 6) for k in shift}) == 1
    )  # equal up to the common reference shift


# --- test 3: the target's own 1-4 terms (and charges) are subtracted -----------------------------
@pytest.mark.parametrize("change", ["coul14", "lj14", "charges"])
def test_target_model_nonbonded_is_subtracted(tmp_path: Path, change: str) -> None:
    """Data made with a changed model P': the fit recovers the true V only with P' as target; with the
    unchanged P it misses them. So E_rest is the target's own, with its 1-4 scales and charges."""
    cfg = tf.load_config(geometry="qm")
    p2 = tf.load_target(changed_package(tmp_path, EMC_PKG, change))
    scans = synth(p2, EMC_SETS, emc_scan_defs(GRID30), EMC_V, cfg)
    right = emc_fit(cfg, scans, p2)
    for s, v in EMC_V.items():
        assert np.max(np.abs(fitted(right, s) - v)) < 1e-6
    wrong = emc_fit(cfg, scans, tf.load_target(EMC_PKG))
    assert max(np.max(np.abs(fitted(wrong, s) - v)) for s, v in EMC_V.items()) > 1e-2
    assert right["molecules"]["EMC"]["target"]["package_system_json_sha256"] == p2.sha256


def test_target_model_14_is_subtracted_with_relaxation(tmp_path: Path) -> None:
    """Test 3 on the relaxed path (DMC, 1-4 Coulomb scale changed)."""
    cfg = tf.load_config(**TIGHT)
    sets = {"DMC_OCOC": [["O02", "C00", "O03", "C04"], ["O02", "C00", "O01", "C05"]]}
    v = {"DMC_OCOC": (5.0, 20.0, 1.0)}
    p2 = tf.load_target(changed_package(tmp_path, DMC_PKG, "coul14"))
    scans = synth(p2, sets, {"DMC-phi": (("O02", "C00", "O03", "C04"), GRID30)}, v, cfg)
    right = tf.fit([tf.make_problem(p2, sets, scans, cfg.restrain)], cfg)
    assert np.max(np.abs(fitted(right, "DMC_OCOC") - v["DMC_OCOC"])) < 1e-6
    wrong = tf.fit(
        [tf.make_problem(tf.load_target(DMC_PKG), sets, scans, cfg.restrain)], tf.load_config()
    )
    assert np.max(np.abs(fitted(wrong, "DMC_OCOC") - v["DMC_OCOC"])) > 1e-2


# --- test 4: DMC symmetry ------------------------------------------------------------------------
def test_dmc_sides_fitted_separately_come_out_equal() -> None:
    cfg = tf.load_config(**TIGHT)
    d = tf.load_target(DMC_PKG)
    a_side, b_side = ["O02", "C00", "O03", "C04"], ["O02", "C00", "O01", "C05"]
    v = (5.0, 20.0, 1.0)
    scans = synth(d, {"DMC_OCOC": [a_side, b_side]}, {"DMC-phi_a": (a_side, GRID30), "DMC-phi_b": (b_side, GRID30)},
                  {"DMC_OCOC": v}, cfg)  # fmt: skip
    res = tf.fit(
        [tf.make_problem(d, {"side_a": [a_side], "side_b": [b_side]}, scans, cfg.restrain)], cfg
    )
    assert np.max(np.abs(fitted(res, "side_a") - fitted(res, "side_b"))) < 1e-6
    assert np.max(np.abs(fitted(res, "side_a") - v)) < 1e-6
    shared = tf.fit(
        [tf.make_problem(d, {"DMC_OCOC": [a_side, b_side]}, scans[:1], cfg.restrain)], cfg
    )
    assert np.max(np.abs(fitted(shared, "DMC_OCOC") - v)) < 1e-6
    assert shared["sets"]["DMC_OCOC"]["quadruples"]["DMC"] == [a_side, b_side]


# --- apply, refusals, input -------------------------------------------------------------------------
def test_apply_gives_rest_plus_fitted_terms(tmp_path: Path) -> None:
    cfg = tf.load_config(geometry="qm")
    e = tf.load_target(EMC_PKG)
    res = emc_fit(cfg, synth(e, EMC_SETS, emc_scan_defs(GRID30), EMC_V, cfg))
    new, tr = tf.apply_torsions(e.doc, res, "f" * 64)
    out = tmp_path / "EMC_t.ucsys"
    shutil.copytree(EMC_PKG, out)
    (out / "system.json").write_text(json.dumps(new))
    applied = tf.FixedChargeRest(tf.load_target(out), [])  # nothing removed: the full applied model
    rest = tf.FixedChargeRest(e, [tf.resolve(e.names, a) for qs in EMC_SETS.values() for a in qs])
    for val in (0.0, 70.0, 180.0):
        x = c.set_dihedral(
            background_nm("EMC", "cc-g"), e.bonds, *tf.resolve(e.names, EMC_SCANS["EMC-chi"]), val
        )
        tors = sum(float(tf.fourier_basis(tf.dihedral_rad(x, tf.resolve(e.names, EMC_SETS[s][0])), (1, 2, 3))
                         @ fitted(res, s)) for s in EMC_SETS)  # fmt: skip
        assert applied.energy(x) == pytest.approx(rest.energy(x) + tors, abs=1e-9)
    assert len(new["molecule_types"]["EMC"]["dihedrals"]) == 19 - 5 + 3
    assert new["provenance"]["transforms"][-1] == tr and tr["fit_sha256"] == "f" * 64
    assert (
        e.doc["molecule_types"]["EMC"]["dihedrals"][0]["form"] == "ryckaert-bellemans"
    )  # input unchanged
    bad = json.loads(json.dumps(e.doc))
    bad["molecule_types"]["EMC"]["dihedrals"][0]["params"]["c0_kjmol"] += 1.0  # C04-O03-C00-O01
    with pytest.raises(ValueError, match="differ from the fit target"):
        tf.apply_torsions(bad, res)


def test_drude_target_is_refused_with_the_hook(tmp_path: Path) -> None:
    out = changed_package(tmp_path, EMC_PKG, "none")
    doc = json.loads((out / "system.json").read_text())
    doc["forcefield"]["drude"] = {"placeholder": True}
    (out / "system.json").write_text(json.dumps(doc))
    with pytest.raises(NotImplementedError, match="claude/fix-cohesion-step0"):
        tf.rest_model(tf.load_target(out), [])


def test_underdetermined_and_unrestrained_are_refused() -> None:
    cfg = tf.load_config(geometry="qm")
    e = tf.load_target(EMC_PKG)
    only_me = synth(e, EMC_SETS, {"EMC-phi_me": (EMC_SCANS["EMC-phi_me"], GRID30)}, EMC_V, cfg)
    with pytest.raises(ValueError, match="under-determined"):
        emc_fit(cfg, only_me, e)
    with pytest.raises(ValueError, match="without a restraint"):
        tf.make_problem(e, {"EMC_chi": EMC_SETS["EMC_chi"]}, only_me, "refitted")


def test_read_scan_checks_atoms_smoke_and_energies(tmp_path: Path) -> None:
    d = tf.load_target(DMC_PKG)
    bg = background_nm("DMC", "cis-cis") * 10.0
    pts = {f"+{v:05.1f}": {"phi_deg": v, "opt": {"xyz_angstrom": bg.tolist(), "energy_hartree": -343.1 - v * 1e-5},
                           "energy": {"energy_hartree": -343.6 - v * 1e-5}} for v in (0.0, 15.0)}  # fmt: skip
    doc = {"species": "DMC", "names": d.names, "scan": {"name": "DMC-phi", "energy_level": "m06-2x/aug-cc-pvtz",
           "geom_level": "b3lyp5-d3bj/def2-svp"}, "points": {"primary": pts}}  # fmt: skip
    f = tmp_path / "s.json"
    f.write_text(json.dumps(doc))
    s = tf.read_scan(f, d)
    assert s.xyz_nm.shape == (2, 12, 3) and np.allclose(s.xyz_nm[0], bg / 10.0)
    assert s.e_qm_kjmol[1] - s.e_qm_kjmol[0] == pytest.approx(-15e-5 * c.KJMOL_PER_HARTREE)
    assert s.source["level"] == "m06-2x/aug-cc-pvtz"
    g = tf.read_scan(f, d, energy="geom")
    assert g.e_qm_kjmol[0] == pytest.approx(-343.1 * c.KJMOL_PER_HARTREE)
    del pts["+015.0"]["energy"]
    f.write_text(json.dumps(doc))
    with pytest.raises(ValueError, match="single point"):
        tf.read_scan(f, d)
    doc["smoke"] = True
    f.write_text(json.dumps(doc))
    with pytest.raises(ValueError, match="smoke"):
        tf.read_scan(f, d, energy="geom")
    doc["names"] = d.names[::-1]
    f.write_text(json.dumps(doc))
    with pytest.raises(ValueError, match="differ"):
        tf.read_scan(f, d, energy="geom", allow_smoke=True)


def test_config_is_marked_proposed_and_matches_the_scans() -> None:
    cfg = tf.load_config()
    assert "proposed, pending the author" in cfg.status
    assert cfg.orders == (1, 2, 3) and cfg.convergence_kjmol == 0.01
    assert (
        cfg.full_below_kjmol == 25.0 and cfg.weight_above == 0.5 and cfg.bands["gap_kjmol"] == 4.2
    )
    assert cfg.molecules["EMC"]["sets"] == EMC_SETS and cfg.molecules["EMC"]["scans"] == list(
        EMC_SCANS
    )
    import tomllib

    scans = tomllib.loads((ROOT / "tools/qm/torsion_scans.toml").read_text())["scan"]
    fitted_scans = {s["name"] for s in scans if s["fitted"]}
    assert fitted_scans == {n for m in cfg.molecules.values() for n in m["scans"]}
