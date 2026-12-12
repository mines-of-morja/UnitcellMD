"""Tests of li_binding_drude.py against cases with known answers (run with the oracle's venv).

The model of the diagnostic is checked as an assembly: closed forms of the pair terms (SI Eq. 15,
17, 20-24), the sum rule that Thole and Tang-Toennies damping do not change the charges, the
polarizability of one Drude atom against its definition, finite-difference forces of the assembled
OpenMM system, and the graph labels of the transcribed tables.
"""

from __future__ import annotations

import dataclasses
import itertools
import math
import sys
from pathlib import Path

import numpy as np
import openmm as mm
import pytest
from openmm import unit

sys.path.insert(0, str(Path(__file__).resolve().parent))
import li_binding_drude as ld
from li_binding import Topology

KE = ld.COULOMB_KJMOL_NM
A3 = ld.NM_PER_ANGSTROM**3


def toy_sites(with_li: bool = True) -> dict[int, ld.Site]:
    """Two heavy atoms, one H and a Li⁺-like atom with Drude particles."""
    sites = {}
    for core, drude, q, alpha, li in (
        (0, 4, 0.3, 1.2 * A3, False),
        (1, 5, -0.5, 0.6 * A3, False),
        (6, 7, 1.0, 0.019 * A3, True),
    ):
        if li and not with_li:
            continue
        sites[core] = ld.Site(core, drude, q, ld.drude_charge(alpha), alpha, li)
    sites[2] = ld.Site(2, None, 0.1, 0.0, None)
    sites[3] = ld.Site(3, None, -0.05, 0.0, None)
    return sites


RNG = np.random.default_rng(7)
POS = RNG.uniform(-0.3, 0.3, size=(8, 3))
POS[[4, 5, 7]] = POS[[0, 1, 6]] + RNG.uniform(-0.004, 0.004, size=(3, 3))  # the DPs, near their DC


def test_damping_limits():
    assert ld.tt_damping(0.0) == pytest.approx(0.0, abs=1e-15)
    assert ld.tt_damping(2.0) == pytest.approx(1.0, abs=1e-12)
    assert ld.thole_damping(0.0, 20.0) == 0.0
    assert ld.thole_damping(5.0, 20.0) == pytest.approx(1.0, abs=1e-12)
    # b = 4.5 Å⁻¹: at 0.2 nm the damping is 1 − e^{-9}(1+9+40.5+121.5+273.375) = 0.9452 (5.5 % off)
    assert ld.tt_damping(0.2) == pytest.approx(1 - math.exp(-9.0) * 445.375, rel=1e-12)


def test_q_d_from_alpha_and_spring():
    # α = k_e q_D² / k: 1 Å³ with k = 1000 kcal/mol/Å² gives q_D = sqrt(1000/332.0637) = 1.7353 e
    q = ld.drude_charge(1.0 * A3)
    assert q == pytest.approx(math.sqrt(1000.0 / 332.0637), rel=2e-5)


def literal_energy(sites, pos, weights, tt=True) -> float:
    """SI Eq. 19-24, written out charge by charge with q_DC = q' + q_D and q_DP = −q_D."""
    e = 0.0
    keys = sorted(sites)
    for ka, kb in itertools.combinations(keys, 2):
        a, b = sites[ka], sites[kb]
        w = weights.get((ka, kb), 1.0)
        r = lambda x, y: float(np.linalg.norm(pos[x] - pos[y]))
        if a.drude is None and b.drude is None:  # Eq. 19 (Coulomb part)
            e += w * KE * a.q * b.q / r(a.core, b.core)
        elif a.drude is None or b.drude is None:  # Eq. 22, 23
            h, p = (a, b) if a.drude is None else (b, a)
            e += w * KE * h.q * (p.q + p.q_d) / r(h.core, p.core)
            e += w * KE * h.q * (-p.q_d) / r(h.core, p.drude)
        else:
            s = ld.thole_s(a, b)
            f = (lambda x: ld.tt_damping(x)) if (tt and (a.is_li or b.is_li)) else (lambda x: 1.0)
            r_cc = r(a.core, b.core)  # Eq. 20
            e += w * KE / r_cc * (
                a.q * b.q + f(r_cc) * (a.q * b.q_d + a.q_d * b.q)
                + ld.thole_damping(r_cc, s) * a.q_d * b.q_d
            )
            r_dd = r(a.drude, b.drude)  # Eq. 21
            e += w * KE / r_dd * ld.thole_damping(r_dd, s) * a.q_d * b.q_d
            for k, n in ((a, b), (b, a)):  # Eq. 24, both orderings
                r_kn = r(k.core, n.drude)
                e += w * KE / r_kn * (
                    f(r_kn) * k.q * (-n.q_d) + ld.thole_damping(r_kn, s) * k.q_d * (-n.q_d)
                )
    return e


def terms_for(sites, weights, tt=True, screened=False):
    terms = []
    for ka, kb in itertools.combinations(sorted(sites), 2):
        w = weights.get((ka, kb), 1.0)
        w_dip = 1.0 if screened and (ka, kb) in weights else w
        terms += ld.pair_terms(sites[ka], sites[kb], w, w_dip, tt=tt)
    return terms


WEIGHTS = {(0, 1): 0.0, (0, 2): 0.5, (1, 3): 0.0}


@pytest.mark.parametrize("tt", [True, False])
def test_pair_terms_match_the_printed_equations(tt):
    sites = toy_sites()
    got = ld.pair_energy(terms_for(sites, WEIGHTS, tt=tt), POS)
    assert got == pytest.approx(literal_energy(sites, POS, WEIGHTS, tt=tt), rel=1e-12)


def test_undamped_limit_is_plain_coulomb_of_the_split_charges():
    # S → 1 (huge s) and no TT: DC carries q' + q_D, DP carries −q_D, every pair except an atom's own.
    sites = toy_sites()
    terms = [(i, j, c0, c1, c2, 1e6) for i, j, c0, c1, c2, _ in terms_for(sites, {}, tt=False)]
    q = np.zeros(8)
    for s in sites.values():
        q[s.core] = s.q + s.q_d
        if s.drude is not None:
            q[s.drude] = -s.q_d
    own = {(s.core, s.drude) for s in sites.values() if s.drude is not None}
    ref = 0.0
    for i, j in itertools.combinations(sorted(set(sites) | {s.drude for s in sites.values() if s.drude}), 2):
        if (i, j) in own:
            continue
        ref += KE * q[i] * q[j] / np.linalg.norm(POS[i] - POS[j])
    assert ld.pair_energy(terms, POS) == pytest.approx(ref, rel=1e-10)


def test_screened_reading_only_changes_excluded_dipole_terms():
    sites = toy_sites()
    excl = ld.pair_energy(terms_for(sites, WEIGHTS), POS)
    scr = ld.pair_energy(terms_for(sites, WEIGHTS, screened=True), POS)
    assert excl != pytest.approx(scr, rel=1e-6)
    none = ld.pair_energy(terms_for(sites, {}), POS)
    none_s = ld.pair_energy(terms_for(sites, {}, screened=True), POS)
    assert none == pytest.approx(none_s, rel=1e-14)


# --- assembled system ------------------------------------------------------------------------


def toy_topology() -> Topology:
    """Li⁺ (0) and a chain A(1)–B(2)–C(3)–D(4) with an H (5) on A, harmonic bonds, small LJ."""
    pos = np.array(
        [[0.45, 0.15, 0.1], [0.0, 0.0, 0.0], [0.14, 0.0, 0.0], [0.2, 0.12, 0.02], [0.34, 0.14, 0.05], [-0.04, 0.09, 0.03]]
    )
    bonds = [(1, 2, 0.14, 2e5), (2, 3, 0.14, 2e5), (3, 4, 0.14, 2e5), (1, 5, 0.1, 2e5)]
    excluded = [(1, 2), (2, 3), (3, 4), (1, 5), (1, 3), (2, 4), (2, 5)]
    return Topology(
        name="toy", positions_nm=pos, cell_nm=None,
        masses_amu=np.array([6.94, 12.0, 16.0, 12.0, 16.0, 1.0]),
        charges_e=np.zeros(6), sigma_nm=np.full(6, 0.3), epsilon_kjmol=np.full(6, 0.4),
        combination_rule="geometric", scale_14_lj=0.5, scale_14_coulomb=0.5,
        bonds=bonds, angles=[(1, 2, 3, 2.0, 400.0), (2, 3, 4, 2.0, 400.0)], periodic=[], rb=[],
        improper_periodic=[], improper_harmonic=[], excluded=excluded, pairs14=[(1, 4), (3, 5)],
        constraints=[],
    )


TOY_PARAMS = [(0.3, 1.2 * A3), (-0.4, 0.7 * A3), (0.25, 1.5 * A3), (-0.3, 0.6 * A3), (0.15, None)]


def toy_system(exclusion="exclude"):
    top = toy_topology()
    ds = ld.build(
        top, solvent_atoms=[1, 2, 3, 4, 5], li=0, solvent_name="toy", sites_params=TOY_PARAMS,
        li_params=(1.0, 0.019 * A3), decouple=[], exclusion=exclusion,
    )
    return top, ds


def test_charges_of_the_assembled_model_sum_to_the_formal_charge():
    _, ds = toy_system()
    assert ds.charges_e.sum() == pytest.approx(1.0 + sum(q for q, _ in TOY_PARAMS), abs=1e-12)


@pytest.mark.parametrize("exclusion", ["exclude", "screened"])
def test_forces_match_finite_differences(exclusion):
    top, ds = toy_system(exclusion)
    pos = ld.initial_positions(ds, top.positions_nm)
    pos += np.random.default_rng(3).normal(scale=0.004, size=pos.shape)
    ctx = mm.Context(ds.system, mm.VerletIntegrator(0.001), mm.Platform.getPlatformByName("Reference"))

    def energy(p):
        ctx.setPositions(p)
        return ctx.getState(getEnergy=True).getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)

    ctx.setPositions(pos)
    f = ctx.getState(getForces=True).getForces(asNumpy=True).value_in_unit(
        unit.kilojoule_per_mole / unit.nanometer
    )
    h = 1e-5
    num = np.zeros_like(pos)
    for i in range(len(pos)):
        for k in range(3):
            plus, minus = pos.copy(), pos.copy()
            plus[i, k] += h
            minus[i, k] -= h
            num[i, k] = -(energy(plus) - energy(minus)) / (2 * h)
    scale = np.abs(num).max()
    assert np.abs(num - np.asarray(f)).max() / scale < 1e-4


def test_assembled_electrostatics_equal_the_python_reference():
    top, ds = toy_system()
    pos = ld.initial_positions(ds, top.positions_nm)
    pos += np.random.default_rng(5).normal(scale=0.004, size=pos.shape)
    weights = {(min(i, j), max(i, j)): 0.0 for i, j in top.excluded}
    weights |= {(min(i, j), max(i, j)): 0.5 for i, j in top.pairs14}
    ref = literal_energy(ds.sites, pos, weights)
    idx = ds.system.getNumForces() - 1  # the explicit electrostatics are added last
    for k in range(ds.system.getNumForces()):
        ds.system.getForce(k).setForceGroup(k)
    ctx = mm.Context(ds.system, mm.VerletIntegrator(0.001), mm.Platform.getPlatformByName("Reference"))
    ctx.setPositions(pos)
    got = ctx.getState(getEnergy=True, groups={idx}).getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
    assert got == pytest.approx(ref, rel=1e-10)


def test_polarizability_of_one_drude_atom_is_alpha():
    """An atom with q' = 0 next to a point charge q at R gains −½ k_e α q² / R⁴ (induction energy)."""
    alpha, q, big_r = 1.5 * A3, 1.0, 2.0
    top = dataclasses.replace(
        toy_topology(),
        positions_nm=np.array([[0.0, 0, 0], [big_r, 0, 0]]),
        masses_amu=np.array([12.0, 1.0]), charges_e=np.zeros(2), sigma_nm=np.full(2, 0.3),
        epsilon_kjmol=np.zeros(2), bonds=[], angles=[], excluded=[], pairs14=[],
    )
    ds = ld.build(
        top, solvent_atoms=[0, 1], li=None, solvent_name="toy",
        sites_params=[(0.0, alpha), (q, None)], li_params=(1.0, 0.0), decouple=[],
    )
    for atom in (0, 1):  # massless particles stay where they are: only the Drude particle relaxes
        ds.system.setParticleMass(atom, 0.0)
    e_on, _ = ld.minimize(ds.system, ld.initial_positions(ds, top.positions_nm))
    # with the DP on its DC the pair of charges (q_D, −q_D) is neutral and the energy is zero
    expected = -0.5 * KE * alpha * q * q / big_r**4
    assert e_on == pytest.approx(expected, rel=2e-3)


def test_spring_equals_openmm_drude_force():
    drude = getattr(mm, "DrudeForce", None)
    if drude is None:
        pytest.skip("no DrudeForce in this OpenMM")
    alpha = 1.3 * A3
    q_d = ld.drude_charge(alpha)
    d = 0.01
    system = mm.System()
    for m in (12.0, 0.4):
        system.addParticle(m)
    force = drude()
    force.addParticle(1, 0, -1, -1, -1, -q_d, alpha, 0.0, 0.0)
    system.addForce(force)
    ctx = mm.Context(system, mm.VerletIntegrator(0.001), mm.Platform.getPlatformByName("Reference"))
    ctx.setPositions([[0, 0, 0], [d, 0, 0]])
    e = ctx.getState(getEnergy=True).getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
    assert e == pytest.approx(ld.K_D_KJMOL_NM2 * d * d, rel=1e-9)


# --- labels of the transcribed tables --------------------------------------------------------

def test_emc_labels_follow_the_graph():
    # carbonyl C 0; O 2 carbonyl; O 1 –CH3 (atom 4, 3 H); O 3 –CH2 (atom 5, 2 H) –CH3 (atom 6, 3 H)
    elements = ["C", "O", "O", "O", "C", "C", "C"] + ["H"] * 8
    bonds = [(0, 1), (0, 2), (0, 3), (1, 4), (3, 5), (5, 6), (4, 7), (4, 8), (4, 9), (5, 10), (5, 11), (6, 12), (6, 13), (6, 14)]
    labels = ld.label_atoms("EMC", elements, bonds)
    assert labels[:7] == ["C41", "O43", "O41", "O42", "C43", "C42", "C44"]
    # H labels as drawn in SI Fig. 1 (page 15): H43 on the O-CH3 (C43), H42 on the ethyl CH3 (C44)
    assert labels[7:] == ["H43"] * 3 + ["H41"] * 2 + ["H42"] * 3


def test_ec_and_dmc_labels():
    ec_el = ["O", "C", "O", "C", "C", "O"] + ["H"] * 4
    ec_b = [(0, 1), (1, 2), (1, 5), (2, 3), (3, 4), (4, 5), (3, 6), (3, 7), (4, 8), (4, 9)]
    assert ld.label_atoms("EC", ec_el, ec_b) == ["O22", "C22", "O21", "C21", "C21", "O21"] + ["H21"] * 4
    dmc_el = ["C", "O", "O", "O", "C", "C"] + ["H"] * 6
    dmc_b = [(0, 1), (0, 2), (0, 3), (2, 4), (3, 5), (4, 6), (4, 7), (4, 8), (5, 9), (5, 10), (5, 11)]
    assert ld.label_atoms("DMC", dmc_el, dmc_b) == ["C52", "O52", "O51", "O51", "C51", "C51"] + ["H51"] * 6


def test_transcribed_charges_of_the_mapped_molecules_are_neutral():
    params = ld.load_parameters()
    elements = ["C", "O", "O", "O", "C", "C", "C"] + ["H"] * 8
    bonds = [(0, 1), (0, 2), (0, 3), (1, 4), (3, 5), (5, 6), (4, 7), (4, 8), (4, 9), (5, 10), (5, 11), (6, 12), (6, 13), (6, 14)]
    labels = ld.label_atoms("EMC", elements, bonds)
    sp = ld.species_sites("EMC", labels, elements, bonds, params)
    assert sum(q for q, _ in sp) == pytest.approx(0.0, abs=5e-4)
    total_alpha = sum(a for _, a in sp if a is not None) / A3
    assert total_alpha == pytest.approx(params["molecules"]["EMC"]["A"], abs=0.02)


def test_fixed_charge_path_reproduces_li_binding():
    """Package charges and LJ, no Drude: the same minima as li_binding.py (needs built packages).

    Set FFCHECK_PACKAGES to a directory made by build_packages.sh; skipped otherwise.
    """
    import os

    import li_binding

    root = os.environ.get("FFCHECK_PACKAGES")
    if not root or not (Path(root) / "m0_EMC.ucsys").exists():
        pytest.skip("FFCHECK_PACKAGES not set")
    path = Path(root) / "m0_EMC.ucsys"
    ref = li_binding.run(path, [1.0])[0]
    got = ld.run(path, "exclude", True, lj="package", charges="package", drude=False)
    assert got["e_bind_kcalmol"] == pytest.approx(ref["e_bind_kcalmol"], abs=2e-3)
