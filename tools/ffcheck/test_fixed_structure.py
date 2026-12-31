"""Tests of fixed_structure.py (written with it, before any step-0 number). Oracle venv:

    tools/oracle/.venv/bin/python -m pytest tools/ffcheck/test_fixed_structure.py

Two tests need local data or the engine and are skipped without them:
- `D2_FRAMES` (folder with D2's `frames/emc_s1a.npz` and `terms.json`) and `V1_PACKAGE` (V-1's `emc_s1_0p5.ucsys`):
  D2's numbers on its own frames;
- `UCMD_DRUDE_ENGINE` (a `ucmd` with Drude single points, ucmd-engine eb50e42 or later): the SCF state against the
  engine.
"""

from __future__ import annotations

import json
import math
import os
import sys
from pathlib import Path

import numpy as np
import openmm as mm
import pytest

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent / "oracle"))
import fixed_structure as fs
import oracle
import test_oracle as to  # the oracle's test packages: EMC with placeholder Drude particles

K_E = oracle.COULOMB_KJMOL_NM
TIGHT = 1e-7  # kJ mol⁻¹ nm⁻¹: SCF tolerance for the closed forms (energy error ~ F²/2k, far below 1e-12)


def two_atom_doc(qa: float, qb: float, *, drude_b: dict | None = None, drude_a: dict | None = None,
                 cell_nm: float | None = None) -> dict:  # fmt: skip
    """Two one-atom molecule types A and B (one molecule each). Placeholder numbers for tests, not parameters."""

    def atom(name, q, drude):
        a = {"name": name, "element": "X", "mass_amu": 20.0, "charge_e": q, "type": name}
        if drude:
            a["drude"] = drude
        return a

    doc = {
        "format": "ucmd-system", "spec_version": "0.2.0", "name": "two-atoms",
        "units": {"length": "nm", "time": "ps", "mass": "amu", "energy": "kJ/mol", "charge": "e",
                  "temperature": "K", "angle": "deg"},
        "periodicity": [cell_nm is not None] * 3,
        "cell_nm": None if cell_nm is None else (np.eye(3) * cell_nm).tolist(),
        "molecule_types": {
            "A": {"formal_charge_e": 0, "atoms": [atom("A", qa, drude_a)], "bonds": []},
            "B": {"formal_charge_e": 0, "atoms": [atom("B", qb, drude_b)], "bonds": []},
        },
        "components": [{"molecule_type": "A", "count": 1}, {"molecule_type": "B", "count": 1}],
        "atom_count": 2,
        "forcefield": {
            "name": "test", "combination_rule": "geometric", "scale_14_lj": 0.5, "scale_14_coulomb": 0.5,
            "atom_types": {"A": {"sigma_nm": 0.30, "epsilon_kjmol": 0.5}, "B": {"sigma_nm": 0.34, "epsilon_kjmol": 0.8}},
        },
    }  # fmt: skip
    if drude_a or drude_b:
        doc["forcefield"]["drude"] = {"thole_screening": "all-drude-pairs", "thole_cutoff_nm": 1.2, "damping": []}
    return doc


def frames_of(x: np.ndarray, cell: float | None = None) -> dict:
    box = np.eye(3) * (cell or 1.0)
    return {"times_ps": np.array([0.0]), "positions_nm": x[None], "boxes_nm": box[None]}


def lj_closed(r: float) -> float:
    sig, eps = math.sqrt(0.30 * 0.34), math.sqrt(0.5 * 0.8)
    return 4 * eps * ((sig / r) ** 12 - (sig / r) ** 6)


DRUDE = {"charge_e": -1.6, "k_kjmol_nm2": 418400.0, "mass_amu": 0.4, "thole_a": 2.6}  # placeholder


def test_two_point_charges_closed_form() -> None:
    r = 0.37
    x = np.array([[0.0, 0.0, 0.0], [r, 0.0, 0.0]])
    res = fs.liquid_terms(two_atom_doc(0.5, -0.5), frames_of(x), scf_tolerance=TIGHT)
    row = res["frames"][0]
    assert row["coulomb"] == pytest.approx(K_E * 0.5 * -0.5 / r, rel=1e-12)
    assert row["lj"] == pytest.approx(lj_closed(r), rel=1e-12)
    assert row["induction"] == 0.0 and row["lj_tail"] == 0.0
    m = res["per_molecule_kJ_mol"]
    assert m["total"] == pytest.approx((K_E * -0.25 / r + lj_closed(r)) / 2, rel=1e-12)


def exact_induction_charge_drude(qa: float, q_dp: float, k: float, r: float) -> float:
    """A point charge qa at 0 and a polarizable atom with q′ = 0 at r on the x axis: its Drude particle sits at
    r + d, U(d) = ½ k d² + k_e qa q_DP [1/(r + d) − 1/r]. The minimum by Newton's method on dU/dd (1-D, exact)."""
    d = 0.0
    for _ in range(100):
        g = k * d - K_E * qa * q_dp / (r + d) ** 2
        h = k + 2 * K_E * qa * q_dp / (r + d) ** 3
        step = g / h
        d -= step
        if abs(step) < 1e-16:
            break
    return 0.5 * k * d * d + K_E * qa * q_dp * (1 / (r + d) - 1 / r)


@pytest.mark.parametrize("r", [0.3, 0.5, 1.0])
def test_charge_and_drude_atom_closed_form(r) -> None:
    x = np.array([[0.0, 0.0, 0.0], [r, 0.0, 0.0]])
    res = fs.liquid_terms(two_atom_doc(1.0, 0.0, drude_b=DRUDE), frames_of(x), scf_tolerance=TIGHT)
    row = res["frames"][0]
    exact = exact_induction_charge_drude(1.0, -1.6, 418400.0, r)
    assert row["induction"] == pytest.approx(exact, rel=1e-9)
    assert row["coulomb"] == pytest.approx(0.0, abs=1e-12)  # q′_B = 0


def test_charge_and_drude_atom_far_field_limit() -> None:
    """At large r the induction tends to −½ α E²/k_e (E = k_e q/r²), the leading order; the deviation shrinks with r."""
    alpha = K_E * 1.6**2 / 418400.0
    dev = []
    for r in (0.5, 1.0, 2.0):
        x = np.array([[0.0, 0.0, 0.0], [r, 0.0, 0.0]])
        ind = fs.liquid_terms(two_atom_doc(1.0, 0.0, drude_b=DRUDE), frames_of(x), scf_tolerance=TIGHT)["frames"][0]
        leading = -0.5 * alpha * (K_E / r**2) ** 2 / K_E
        dev.append(abs(ind["induction"]) / abs(leading) - 1)
    assert dev[0] > dev[1] > dev[2] > 0 and dev[1] < 0.01


def exact_two_drudes(qa: float, qb: float, dra: dict, drb: dict, r: float) -> float:
    """Two polarizable one-atom molecules on the x axis, written from the spec's site formula (§5.4; w = 1, g = S
    below the cutoff, f = 1), minimized over the two Drude displacements along x (by symmetry) with Newton's method
    on central differences. Returns E_SCF − E(d = 0)."""
    alpha = [K_E * d["charge_e"] ** 2 / d["k_kjmol_nm2"] for d in (dra, drb)]
    s = 0.5 * (dra["thole_a"] + drb["thole_a"]) / (alpha[0] * alpha[1]) ** (1 / 6)

    def energy(v):
        da, db = v
        sa = [(0.0, qa), (0.0, -dra["charge_e"]), (da, dra["charge_e"])]  # p, c, D of A
        sb = [(r, qb), (r, -drb["charge_e"]), (r + db, drb["charge_e"])]
        e = 0.5 * dra["k_kjmol_nm2"] * da**2 + 0.5 * drb["k_kjmol_nm2"] * db**2
        for m, (xa, q1) in enumerate(sa):
            for n, (xb, q2) in enumerate(sb):
                dist = abs(xb - xa)
                g = 1.0 - (1.0 + 0.5 * s * dist) * math.exp(-s * dist) if (m > 0 and n > 0) else 1.0
                e += K_E * g * q1 * q2 / dist
        return e

    v = np.zeros(2)
    h = 1e-6
    for _ in range(50):
        grad = np.array([(energy(v + h * e) - energy(v - h * e)) / (2 * h) for e in np.eye(2)])
        hess = np.array([[(energy(v + h * a + h * b) - energy(v + h * a - h * b) - energy(v - h * a + h * b)
                           + energy(v - h * a - h * b)) / (4 * h * h) for b in np.eye(2)] for a in np.eye(2)])  # fmt: skip
        step = np.linalg.solve(hess, grad)
        v = v - step
        if np.abs(step).max() < 1e-14:
            break
    return energy(v) - energy(np.zeros(2))


def test_two_drude_atoms_with_thole_closed_form() -> None:
    r = 0.32
    da = {"charge_e": -1.2, "k_kjmol_nm2": 418400.0, "mass_amu": 0.4, "thole_a": 2.6}
    x = np.array([[0.0, 0.0, 0.0], [r, 0.0, 0.0]])
    res = fs.liquid_terms(two_atom_doc(0.6, -0.4, drude_a=da, drude_b=DRUDE), frames_of(x), scf_tolerance=TIGHT)
    row = res["frames"][0]
    assert row["coulomb"] == pytest.approx(K_E * 0.6 * -0.4 / r, rel=1e-12)
    assert row["induction"] == pytest.approx(exact_two_drudes(0.6, -0.4, da, DRUDE, r), rel=1e-7)
    assert row["liquid_scf_terms"]["thole"] != 0.0


def test_periodic_drude_decomposition_matches_the_cluster(tmp_path) -> None:
    """D2's check, now with Drude particles: the EMC dimer (placeholder Drude particles, damping, K_LJ) in a 6 nm box
    with PME against the same dimer without a box, every intermolecular term within 0.1 kJ/mol; molecule types,
    exclusions, 1-4 pairs and the molecules' own induction enter both sides through `single_molecule`."""
    per = fs.read_document(to.drude_emc_package(tmp_path, n=2, cell_nm=6.0))
    iso = fs.read_document(to.drude_emc_package(tmp_path, n=2))
    x = np.load(to.drude_emc_package(tmp_path, n=2, cell_nm=6.0, scale=0.91) / "positions.npy")
    rp = fs.liquid_terms(per, frames_of(x, 6.0), cutoff_nm=2.9, ewald_tolerance=1e-7, tail=False, box="package")
    ri = fs.liquid_terms(iso, frames_of(x))
    a, b = rp["frames"][0], ri["frames"][0]
    for term in ("coulomb", "lj", "induction"):
        assert a[term] == pytest.approx(b[term], abs=0.1), term
    for term in ("bond", "angle", "dihedral", "improper", "lj14"):
        assert abs(a[term]) < 1e-9 and abs(b[term]) < 1e-9, term
    assert b["coulomb"] != 0.0 and b["lj"] < -1.0 and b["induction"] != 0.0  # a real contact


def test_a_molecule_split_across_the_box_is_refused(tmp_path) -> None:
    """Each molecule alone is evaluated at its stored coordinates, so a frame must hold whole molecules. An atom shifted
    by one box vector leaves the liquid unchanged (the bonded terms, unperiodic, would even cancel), but the molecule
    alone would be torn apart: refused, never computed."""
    doc = fs.read_document(to.drude_emc_package(tmp_path, n=2, cell_nm=6.0))
    x = np.load(to.drude_emc_package(tmp_path, n=2, cell_nm=6.0, scale=0.91) / "positions.npy")
    fs.liquid_terms(doc, frames_of(x, 6.0), tail=False, box="package")  # whole: accepted
    x = x.copy()
    x[3, 0] += 6.0
    with pytest.raises(ValueError, match="whole"):
        fs.liquid_terms(doc, frames_of(x, 6.0), tail=False, box="package")


def test_recompose_puts_a_model_on_frames(tmp_path) -> None:
    ref = fs.read_document(to.REFERENCE / "EMC")
    ref = {**ref, "components": [{"molecule_type": "EMC", "count": 3}], "atom_count": 45,
           "cell_nm": (np.eye(3) * 3.0).tolist(), "periodicity": [True] * 3}  # fmt: skip
    model = fs.read_document(to.drude_emc_package(tmp_path, n=1))
    doc = fs.recompose(model, ref)
    assert doc["components"] == ref["components"] and doc["atom_count"] == 45 and doc["cell_nm"] == ref["cell_nm"]
    assert doc["spec_version"] == "0.2.0" and "drude" in doc["forcefield"]
    bad = json.loads(json.dumps(model))
    bad["molecule_types"]["EMC"]["atoms"][3]["name"] = "Q9"
    with pytest.raises(ValueError, match="atom"):
        fs.recompose(bad, ref)
    bad = json.loads(json.dumps(model))
    bad["molecule_types"]["EMC"]["bonds"][0]["atoms"] = [0, 14]
    with pytest.raises(ValueError, match="bond"):
        fs.recompose(bad, ref)


def test_scf_fails_loudly() -> None:
    x = np.array([[0.0, 0.0, 0.0], [0.3, 0.0, 0.0]])
    top = oracle.topology_from_document(two_atom_doc(1.0, 0.0, drude_b=DRUDE), x)
    ev = fs.Evaluator.make(top)
    with pytest.raises(fs.ScfError):
        fs.relax_drudes(ev.pol, top, x, tolerance=1e-30, max_iterations=3)


def test_gas_phase_fixed_charge_reference_molecule() -> None:
    top = fs.single_molecule(fs.read_document(to.REFERENCE / "EMC"))
    x = np.load(to.REFERENCE / "EMC" / "positions.npy")
    ref = json.loads((to.REFERENCE / "EMC" / "terms.json").read_text())["terms_kjmol"]
    res = fs.gas_phase(top, x, minimize=True)
    assert res["single_point"]["E"] == pytest.approx(ref["total"], rel=1e-12)
    m = res["minimized"]
    assert m["E"] < res["single_point"]["E"] - 1.0
    system = oracle.molecular_system(top)
    _, f = oracle.evaluate(system, np.array(m["positions_nm"]))
    assert np.sqrt((f**2).mean()) < 1e-2  # a stationary point


def test_gas_phase_drude_molecule(tmp_path) -> None:
    doc = fs.read_document(to.drude_emc_package(tmp_path, n=1))
    top = fs.single_molecule(doc)
    x = np.load(to.REFERENCE / "EMC" / "positions.npy")
    res = fs.gas_phase(top, x, minimize=True)
    sp, m = res["single_point"], res["minimized"]
    assert sp["induction"] < 0.0  # the molecule polarizes itself (all-drude-pairs screening, §5.4)
    assert sp["E"] == pytest.approx(sp["permanent"]["total"] + sp["induction"], rel=1e-12)
    assert m["E"] < sp["E"]
    # at the minimum the atoms are stationary with the Drude particles relaxed
    pol = oracle.molecular_system(top)
    ev = fs.Evaluator.make(top)
    r = ev.evaluate(np.array(m["positions_nm"]), scf_tolerance=TIGHT)
    _, f = oracle.evaluate(pol, oracle.extended_positions(top, np.array(m["positions_nm"]), r["displacement_nm"]))
    assert np.sqrt((f[: top.n_atoms] ** 2).mean()) < 1e-2


def test_gas_phase_restraint_is_reported_apart() -> None:
    top = fs.single_molecule(fs.read_document(to.REFERENCE / "EMC"))
    x = np.load(to.REFERENCE / "EMC" / "positions.npy")
    restraint = mm.CustomTorsionForce("0.5*kr*(1 - cos(theta - t0))")
    restraint.addGlobalParameter("kr", 50.0)
    restraint.addGlobalParameter("t0", 1.0)
    restraint.addTorsion(2, 0, 1, 4)
    free = fs.gas_phase(top, x)["single_point"]
    held = fs.gas_phase(top, x, extra_forces=[restraint])["single_point"]
    assert held["permanent"]["extra"] > 0.0
    assert held["E"] == pytest.approx(free["E"], rel=1e-12)  # the terms leave the restraint out


D2 = os.environ.get("D2_FRAMES")
V1 = os.environ.get("V1_PACKAGE")


@pytest.mark.skipif(D2 is None or V1 is None, reason="set D2_FRAMES and V1_PACKAGE (local run data)")
def test_reproduces_d2_on_its_frames() -> None:
    """D2's per-frame terms (studies/2026-12-21_m1-emc-cohesion-terms, terms.json) on two of its frames."""
    frames = dict(np.load(Path(D2) / "frames" / "emc_s1a.npz"))
    d2 = json.loads((Path(D2) / "terms.json").read_text())["emc_s1a"]["frames"]
    res = fs.liquid_terms(fs.read_document(Path(V1)), frames, select=[0, 10], box="package")
    for row in res["frames"]:
        ref = d2[row["frame"]]
        assert row["time_ps"] == pytest.approx(ref["time_ps"], abs=1e-6)
        for term in ("coulomb", "lj", "lj_tail"):
            assert row[term] == pytest.approx(ref[term], rel=1e-9), term
        for term in ("bond", "angle", "dihedral", "improper", "lj14"):
            assert abs(row[term]) < 1e-6, term


ENGINE = os.environ.get("UCMD_DRUDE_ENGINE")


@pytest.mark.skipif(ENGINE is None, reason="set UCMD_DRUDE_ENGINE to a ucmd binary with Drude single points")
def test_scf_state_matches_ucmd_singlepoint(tmp_path) -> None:
    """End to end: the SCF state of a periodic Drude fixture (three EMC, placeholder Drude particles, damping, K_LJ,
    PME, tail) given to `ucmd singlepoint`. The engine's energy must equal the tool's SCF total within the
    conformance tolerance, and the engine must see the Drude particles relaxed (|F| below the SCF tolerance plus
    the conformance tolerance on forces)."""
    pkg = to.drude_emc_package(tmp_path, n=3, cell_nm=3.0)
    top = oracle.load_topology(pkg)
    ev = fs.Evaluator.make(top, cutoff_nm=1.2, ewald_tolerance=1e-6)
    r = ev.evaluate(top.positions_nm, top.cell_nm, scf_tolerance=fs.SCF_TOLERANCE)
    x = oracle.extended_positions(top, top.positions_nm, r["displacement_nm"])
    providers = ('cutoff_nm = 1.2\ncoulomb = "pme"\newald_tolerance = 1e-6\ndispersion_correction = true\n'
                 "neighbor_skin_nm = 0.1")  # fmt: skip
    to.ENGINE = ENGINE
    report, f_engine = to.engine_singlepoint(pkg, x, providers, tmp_path / "engine")
    tool_total = r["scf"]["total"] + oracle.lj_tail_energy(top, 1.2)
    assert tool_total == pytest.approx(report["energy_kjmol"], rel=to.CONFORMANCE_ENERGY)
    f_drude = np.sqrt((f_engine[top.n_atoms :] ** 2).sum(axis=1)).max()
    assert f_drude < fs.SCF_TOLERANCE + to.CONFORMANCE_FORCE * np.abs(f_engine).max()
