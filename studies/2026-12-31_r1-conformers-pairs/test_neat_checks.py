"""Tests of neat_checks.py against closed forms, an independent NumPy model and committed results. Oracle venv:

    tools/oracle/.venv/bin/python -m pytest studies/2026-12-31_r1-conformers-pairs

The Drude parameters in these tests are the oracle's placeholders, not R0's or R1's. Tests that need the built packages
(`run.sh packages`) are skipped without them.
"""

from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import numpy as np
import openmm as mm
import pytest

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(HERE))
import neat_checks as nc

for folder in ("tools/oracle", "tools/ffcheck"):
    sys.path.insert(0, str(REPO / folder))
import fixed_structure as fs
import oracle
import test_fixed_structure as tf
import test_oracle as to

K_E = oracle.COULOMB_KJMOL_NM
Q_D, K_D = tf.DRUDE["charge_e"], tf.DRUDE["k_kjmol_nm2"]


def emc_model(tmp_path: Path) -> tuple[nc.Model, np.ndarray]:
    """The oracle's EMC with placeholder Drude particles, no damping; a contact dimer."""
    pkg = to.drude_emc_package(tmp_path, n=2, damped=False)
    return nc.model_from_document("test", "EMC", fs.read_document(pkg)), np.load(pkg / "positions.npy")


def openmm_in_field(top: oracle.Topology, x: np.ndarray, field: np.ndarray) -> tuple[float, float]:
    """(relaxed, Drude particles on their cores) electrostatic energy in a uniform field, by the oracle's system and the
    tool's SCF. The field acts on every charge, and its force group is the Coulomb group, so that the SCF feels it."""
    system = oracle.molecular_system(top)
    force = mm.CustomExternalForce("-q*(ex*x + ey*y + ez*z)")
    force.addPerParticleParameter("q")
    for name, value in zip(("ex", "ey", "ez"), field, strict=True):
        force.addGlobalParameter(name, float(value))
    q = top.charges_e.astype(float).copy()
    q[top.drude.atom] -= top.drude.charge_e
    for i, qi in enumerate(np.concatenate([q, top.drude.charge_e])):
        force.addParticle(i, [float(qi)])
    force.setForceGroup(5)
    system.addForce(force)
    ev = fs.Evaluator(top, system, None, system, fs._context(system))
    d = fs.relax_drudes(ev.pol, top, x, tolerance=1e-7).displacement_nm
    return nc.electrostatics(ev, x, d), nc.electrostatics(ev, x, np.zeros_like(d))


# --- the analytic cases ---------------------------------------------------------------------------------------------


@pytest.mark.parametrize("field", [(50.0, 0.0, 0.0), (0.0, -200.0, 90.0)])
def test_one_polarizable_atom_in_a_uniform_field(field) -> None:
    """U = −½ α' E² with α' = q_DP²/k, exact at any field strength, because field and spring are both linear."""
    doc = tf.two_atom_doc(0.0, 0.3, drude_b=tf.DRUDE)
    doc["components"], doc["atom_count"] = [{"molecule_type": "B", "count": 1}], 1
    x = np.array([[0.1, 0.2, -0.3]])
    top, e = oracle.topology_from_document(doc, x), np.array(field)
    exact = -0.5 * Q_D**2 / K_D * float(e @ e)
    relaxed, cores = openmm_in_field(top, x, e)
    assert relaxed - cores == pytest.approx(exact, rel=1e-9)
    sm = nc.SpecModel(top, field=e)
    assert sm.relax(x)[0] - sm.permanent(x) == pytest.approx(exact, rel=1e-9)


@pytest.mark.parametrize("big", [1.0, -1.0])
@pytest.mark.parametrize("r", [0.3, 0.6])
def test_one_polarizable_atom_next_to_a_charge(r, big) -> None:
    """One atom has no dipole of its own: the whole induction is response, negative for either sign of the charge."""
    doc = tf.two_atom_doc(big, 0.0, drude_b=tf.DRUDE)
    x = np.array([[0.0, 0.0, 0.0], [r, 0.0, 0.0]])
    top = oracle.topology_from_document(doc, x)
    rows = fs.liquid_terms(doc, tf.frames_of(x), scf_tolerance=1e-7)["frames"][0]
    exact = tf.exact_induction_charge_drude(big, Q_D, K_D, r)
    assert exact < 0.0
    assert rows["induction"] == pytest.approx(exact, rel=1e-9)
    sm = nc.SpecModel(top)
    assert sm.relax(x)[0] - sm.permanent(x) == pytest.approx(exact, rel=1e-6)


def test_a_molecule_in_a_field_shows_where_the_sign_comes_from(tmp_path) -> None:
    """The heart of README §4. A molecule that polarizes itself has a dipole μ⁰ in its Drude particles. By the difference
    E(relaxed) − E(cores), with field minus without, its 'induction' in a field E is −μ⁰·E − ½ E·A·E: the first term changes
    sign with E, so the sum is positive for one of the two directions of a weak field. The response is negative for both."""
    m, x = emc_model(tmp_path)
    x = x[: m.n_atoms]
    top = m.one.top
    e0, c0 = openmm_in_field(top, x, np.zeros(3))
    mu0 = (top.drude.charge_e[:, None] * nc.SpecModel(top).relax(x)[1]).sum(axis=0)
    assert np.linalg.norm(mu0) > 1e-3  # e·nm: the molecule does polarize itself
    e = 20.0 * mu0 / np.linalg.norm(mu0)
    plus, minus = (a - b - (e0 - c0) for a, b in (openmm_in_field(top, x, s * e) for s in (1, -1)))
    assert plus < 0.0 < minus
    assert 0.5 * (plus - minus) == pytest.approx(-float(mu0 @ e), rel=1e-3)
    assert 0.5 * (plus + minus) < 0.0
    checks = nc.field_checks(top, x, 20.0)["rows"]
    assert all(r["response"] < 0.0 for r in checks)
    assert any(r["step0_definition"] > 0.0 for r in checks)
    for r in checks:
        assert r["step0_definition"] == pytest.approx(r["response"] + r["minus_mu0_E"], abs=1e-9)


@pytest.mark.parametrize("big", [0.5, -0.5])
def test_a_molecule_next_to_a_charge(tmp_path, big) -> None:
    m, x = emc_model(tmp_path)
    x, top = x[: m.n_atoms], m.one.top
    where = x.mean(axis=0) + np.array([0.0, 0.55, 0.0])
    _, d0 = nc.SpecModel(top).relax(x)
    sm = nc.SpecModel(top, charges=((big, where),))
    assert sm.relax(x)[0] - sm.energy_and_force(x, d0)[0] < -0.01


# --- the split, and the independent model ------------------------------------------------------------------------------


def test_numpy_model_equals_openmm(tmp_path) -> None:
    m, x = emc_model(tmp_path)
    rng = np.random.default_rng(7)
    top = m.two.top
    sm = nc.SpecModel(top)
    for d in (np.zeros((len(top.drude.atom), 3)), rng.normal(0.0, 0.005, (len(top.drude.atom), 3))):
        e, f = sm.energy_and_force(x, d)
        assert e == pytest.approx(nc.electrostatics(m.two, x, d), rel=1e-10)
        assert np.allclose(f, fs._drude_forces(m.two.pol, top.n_atoms), rtol=0, atol=1e-6)
    d = fs.relax_drudes(m.two.pol, top, x, tolerance=1e-7).displacement_nm
    assert sm.relax(x)[0] == pytest.approx(nc.electrostatics(m.two, x, d), rel=1e-10)


def test_split_adds_up_and_the_response_is_never_positive(tmp_path) -> None:
    m, x = emc_model(tmp_path)
    ref = fs.liquid_terms(nc.cluster_document(m.doc, "EMC", 2), tf.frames_of(x), scf_tolerance=1e-6)["frames"][0]
    for shift in (0.0, 0.05, 0.2, 1.0):
        y = x.copy()
        y[m.n_atoms :] += np.array([0.0, shift, 0.0])
        r = nc.induction_split(m.two, m.one, y)
        assert r["self_dipole"] + r["response"] == pytest.approx(r["induction"], abs=1e-6)
        assert r["response"] <= nc.RESPONSE_TOLERANCE
        if shift == 0.0:
            assert r["induction"] == pytest.approx(ref["induction"], abs=1e-6)
            assert r["coulomb"] == pytest.approx(ref["coulomb"], abs=1e-9)
            assert r["lj"] == pytest.approx(ref["lj"] + ref["lj14"], abs=1e-9)


def test_without_self_dipoles_the_induction_is_all_response(tmp_path) -> None:
    m, x = emc_model(tmp_path)
    one = nc.SpecModel(m.one.top, intra_permanent=False)
    e, d = one.relax(x[: m.n_atoms])
    assert np.abs(d).max() < 1e-12 and e == pytest.approx(one.permanent(x[: m.n_atoms]), abs=1e-9)
    assert nc.pair_without_self_dipoles(m, x[: m.n_atoms], x[m.n_atoms :])["induction"] < 0.0


# --- rules and bookkeeping ----------------------------------------------------------------------------------------------


@pytest.mark.parametrize(
    ("species", "rho", "word"), [("EMC", 1.154, "overbinds"), ("DMC", 1.188, "agrees"), ("EC", 0.803, "agrees")]
)
def test_d3_rule_gives_the_committed_m1_readings(species, rho, word) -> None:
    rows = list(nc.qm_pairs(species).values())
    r = nc.ratio_reading(np.array([p["m1"]["total"] for p in rows]), np.array([p["qm"]["total"] for p in rows]), "m1")
    assert r["rho"] == pytest.approx(rho, abs=5e-4) and word in r["reading"]


def test_esp_of_the_fit_reproduces_its_stored_error() -> None:
    import pol_r1_common as prc

    m = json.loads((REPO / "tools/qm/results/r1_minima_EC.json").read_text())
    esp = m["conformers"]["template"]["esp"]
    x, s = np.array(esp["xyz_angstrom"]), esp["sets"]["mk"]
    q = np.linspace(-0.5, 0.5, len(x))
    q -= q.mean()

    class Top:
        charges_e = q

    r = nc.esp_compare(Top, x / 10.0, None, s)
    assert r["rms_au"] == pytest.approx(prc.esp_rms(x, s["points_angstrom"], s["esp_au"], q), rel=1e-12)


def test_dipole_unit() -> None:
    mu = nc.dipole_debye(np.array([[0.0, 0.0, 0.0], [0.1, 0.0, 0.0]]), np.array([-1.0, 1.0]))
    assert mu[0] == pytest.approx(4.80320, abs=1e-4)  # 1 e·Å


def test_boltzmann_mean_of_two_states() -> None:
    rt = 8.31446261815324e-3 * nc.T_K
    assert nc.conformer_mean_energy({"a": 0.0, "b": rt * math.log(2)}, {"a": 1, "b": 2}) == pytest.approx(
        rt * math.log(2) / 2
    )


def test_self_dipole_rule_needs_both_errors_to_grow() -> None:
    def row(esp_with: float, mu_with: float) -> dict:
        minimum = {"esp_permanent": {"rms_au": 2.0}, "esp_with_self_dipoles": {"rms_au": esp_with}}
        return {"fitted_to": ["a"], "minima": {"a": minimum}, "snapshot_dipole_rms_error_permanent_D": 0.4,
                "snapshot_dipole_rms_error_with_self_dipoles_D": mu_with}  # fmt: skip

    assert nc.self_dipole_rule(row(3.0, 0.6)).startswith("defect")
    assert nc.self_dipole_rule(row(3.0, 0.3)).startswith("no defect")
    assert nc.self_dipole_rule(row(1.0, 0.6)).startswith("no defect")


def test_order_check_refuses_a_permuted_molecule(tmp_path) -> None:
    m, x = emc_model(tmp_path)
    x = x[: m.n_atoms]
    el = [a["element"] for a in m.doc["molecule_types"]["EMC"]["atoms"]]
    nc.check_pair_order(m.one.top, x, el, m.doc, "EMC", "ok")
    names = [a["name"] for a in m.doc["molecule_types"]["EMC"]["atoms"]]
    i, j = names.index("C04"), names.index("C06")  # two methyl carbons, same element, other bonds
    y = x.copy()
    y[[i, j]] = y[[j, i]]
    with pytest.raises(ValueError, match="bonds"):
        nc.check_pair_order(m.one.top, y, el, m.doc, "EMC", "swapped")


packages = pytest.mark.skipif(not (nc.PACKAGES / "emc_m1.ucsys").exists(), reason="run.sh packages first")


@packages
@pytest.mark.parametrize("species", ["EMC", "DMC"])
def test_m1_conformers_repeat_the_older_study(species) -> None:
    old = json.loads(nc.M1_CONFORMERS.read_text())[species]
    new = nc.conformers("m1", species)
    assert new["reading"] == old["reading"] == "B"
    for c, r in new["conformers"].items():
        assert r["gap_model_kjmol"] == pytest.approx(old["conformers"][c]["gap_model_kjmol"], abs=1e-3)
        assert sum(r["gap_terms_kjmol"].values()) == pytest.approx(r["gap_model_kjmol"], abs=1e-9)
