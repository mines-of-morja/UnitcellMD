"""Tests of refit.py: the fit gives back known charges and R1's own, the linear map against the engine, the readings. Oracle venv:

    tools/oracle/.venv/bin/python -m pytest studies/2026-12-31_r1-qprime-selfdipoles

The molecule is the oracle's EMC with its placeholder Drude parameters, not R1's. Tests that need the built packages
(`run.sh packages`) are skipped without them.
"""

from __future__ import annotations

import dataclasses
import json
import sys
from pathlib import Path

import numpy as np
import pytest

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(HERE))
import refit as rf

sys.path.insert(0, str(REPO / "tools/oracle"))
import test_oracle as to

nc, prc = rf.nc, rf.prc


@pytest.fixture
def emc(tmp_path):
    """One EMC with placeholder Drude particles, its QM geometries and points."""
    doc = nc.fs.read_document(to.drude_emc_package(tmp_path, n=1, damped=False))
    return nc.fs.single_molecule(doc, "EMC"), rf.load_data("EMC")


def neutral_charges(data: rf.Data, seed: int = 3) -> np.ndarray:
    """Charges of the size of a carbonate's, equal within the classes, Σq = 0."""
    classes = prc.topological_classes(data.elements, data.bonds)
    rng = np.random.default_rng(seed)
    q = {k: rng.uniform(-0.8, 0.8) for k in sorted(set(classes))}
    q = np.array([q[k] for k in classes])
    return q - q.mean()


def test_the_map_is_the_engines_response_to_small_charges(emc):
    """μ = M q′ against the relaxed Drude particles of OpenMM (neat_checks' evaluator), for charges so small that the displacement
    is. The error must fall with the charges, because it is the finite displacement."""
    top, data = emc
    x, q = data.x[0], neutral_charges(data)
    mu = (rf.dipole_map(top, x) @ q).reshape(-1, 3) / rf.BOHR_PER_NM
    error = []
    for scale in (1e-1, 1e-2):
        t = dataclasses.replace(top, charges_e=scale * q)
        d = nc.fs.Evaluator.make(t).evaluate(x, scf_tolerance=1e-6)["displacement_nm"]
        error.append(np.abs(top.drude.charge_e[:, None] * d / scale - mu).max() / np.abs(mu).max())
    assert np.abs(mu).max() > 1e-4
    assert error[1] < 1e-3 and error[1] < 0.2 * error[0]


def test_known_charges_come_back_from_the_engines_potential(emc):
    """A potential made by the engine's own model (relaxed finite Drude charges) with known small charges, both conformers at once: the
    fit with self-dipoles gives them back, the fit without does not."""
    top, data = emc
    q = 1e-2 * neutral_charges(data)
    data = dataclasses.replace(
        data, esp=[rf.engine_potential(top, q, x, p) for x, p in zip(data.x, data.pts, strict=True)]
    )
    with_dipoles = np.array(rf.resp(data, top, restrained=False)["charges"])
    without = np.array(rf.resp(data, top, self_dipoles=False, restrained=False)["charges"])
    assert np.abs(with_dipoles - q).max() < 1e-2 * np.abs(q).max()
    assert np.abs(without - q).max() > 5 * np.abs(with_dipoles - q).max()


def test_known_charges_come_back_exactly_from_the_linear_potential(emc):
    top, data = emc
    q = neutral_charges(data)
    data = dataclasses.replace(data, esp=[rf.design(top, x, p) @ q for x, p in zip(data.x, data.pts, strict=True)])
    fit = rf.resp(data, top, restrained=False)
    assert np.abs(np.array(fit["charges"]) - q).max() < 1e-8
    assert sum(prc.round_charges(fit["charges"], fit["classes"], 0)) == pytest.approx(0.0, abs=1e-12)


@pytest.mark.parametrize("species", ["EMC", "EC"])
def test_without_self_dipoles_it_is_r1s_resp(species):
    """The new argument of pol_r1_common gives the same bits as the old way (no package needed)."""
    d = rf.load_data(species)
    x = [y * 10.0 for y in d.x]
    old = prc.resp_two_stage(d.elements, d.bonds, x, d.pts, d.esp, d.charge, d.restrained)
    new = prc.resp_two_stage(d.elements, d.bonds, x, d.pts, d.esp, d.charge, d.restrained, design=prc._design(x, d.pts))
    assert old == new


def test_the_diagnostics_parts_add_up(emc):
    """M is linear in the charge–dipole weights: 1-4 pairs and the pairs beyond give the whole map, no pairs give nothing."""
    top, data = emc
    near = rf.dipole_map(top, data.x[0], lambda w: w == top.scale_14_coulomb)
    far = rf.dipole_map(top, data.x[0], lambda w: w == 1.0)
    assert np.abs(near).max() > 0 and np.abs(far).max() > 0
    np.testing.assert_allclose(near + far, rf.dipole_map(top, data.x[0]), atol=1e-14)
    assert np.abs(rf.dipole_map(top, data.x[0], lambda w: w < 0)).max() == 0.0


def test_conditioning_of_a_known_case():
    """Two directions with Σq = 0 in three free atoms, a diagonal design: (1,−1,0)/√2 and (1,1,−2)/√6."""
    rows = [np.diag([3.0, 3.0, 1.0])]
    c = rf.conditioning(rows, [0, 1, 2])
    assert c["free_directions"] == 2
    assert c["condition_number"] == pytest.approx(9.0 / ((9 + 9 + 4) / 6))
    assert np.abs(c["softest_direction"]) == pytest.approx(np.array([1, 1, 2]) / np.sqrt(6))
    two = rf.conditioning(rows, [0, 0, 1])  # atoms 0 and 1 equal: one direction left
    assert two["free_directions"] == 1 and two["condition_number"] == pytest.approx(1.0)


def monomer(esp: float, mu: float) -> dict:
    e = {"rms_au": esp}
    return {"fitted_to": ["a"], "minima": {"a": {"esp_with_self_dipoles": e, "esp_permanent": e}},
            "snapshot_dipole_rms_error_with_self_dipoles_D": mu, "snapshot_dipole_rms_error_permanent_D": mu}  # fmt: skip


def test_the_readings():
    r1 = monomer(2.0, 0.4)
    assert rf.fit_reading(monomer(1.9, 0.3), r1)["reading"] == "succeeds in full"
    assert rf.fit_reading(monomer(2.1, 0.3), r1)["reading"] == "succeeds in part"
    assert rf.fit_reading(monomer(1.9, 0.5), r1)["reading"] == "succeeds in part"
    assert rf.fit_reading(monomer(2.1, 0.5), r1)["reading"] == "fails (defect)"
    ok, bad = {"EC": {"reading": "succeeds in part"}}, {"EC": {"reading": "fails (defect)"}}
    fine = {"EC": "no sign of it"}
    assert rf.evidence(ok, fine, {"EC": "R1C underbinds"}) == "for the candidate"
    assert rf.evidence(ok, fine, {"EC": "R1C overbinds"}) == "mixed"
    assert rf.evidence(ok, {"EC": "ill-determined"}, {"EC": "R1C agrees"}) == "against the candidate"
    assert rf.evidence(bad, fine, {"EC": "R1C agrees"}) == "against the candidate"


# --- on the built packages ---------------------------------------------------------------------------------------------


def package(species: str, model: str) -> dict:
    p = nc.PACKAGES / f"{species.lower()}_{model}.ucsys"
    if not p.exists():
        pytest.skip("packages not built (run.sh packages)")
    return nc.fs.read_document(p)


def test_pf6_has_no_field_of_its_own():
    """Every pair is 1-2 or 1-3, so no self-dipoles and nothing for the refit to change."""
    top = nc.fs.single_molecule(package("PF6", "r1"), "PF6")
    assert np.abs(rf.dipole_map(top, rf.load_data("PF6").x[0])).max() == 0.0


@pytest.mark.parametrize("species", rf.SOLVENTS)
def test_the_candidate_differs_from_r1_only_in_the_charges(species):
    a, b = package(species, "r1"), package(species, "r1c")
    ma, mb = (json.loads(json.dumps(d["molecule_types"][species])) for d in (a, b))
    moved = [x.pop("charge_e") - y.pop("charge_e") for x, y in zip(ma["atoms"], mb["atoms"], strict=True)]
    assert max(map(abs, moved)) > 0
    assert sum(x["charge_e"] for x in b["molecule_types"][species]["atoms"]) == pytest.approx(0.0, abs=1e-12)
    assert ma == mb and a["forcefield"] == b["forcefield"]
