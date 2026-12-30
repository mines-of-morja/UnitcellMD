"""The oracle itself is validated against an independent NumPy implementation (spike S2)."""

import json
import math
import os
from pathlib import Path

import numpy as np
import openmm as mm
import oracle
import pytest

FIXTURES = Path(__file__).resolve().parents[2] / "spec" / "fixtures" / "valid"


def numpy_lj(pkg: oracle.Package, cutoff_nm: float, shift: bool) -> tuple[float, np.ndarray, float]:
    """Brute-force minimum-image LJ for a cubic box: energy, forces, virial trace (sum r_ij . F_ij)."""
    box = pkg.cell_nm[0, 0]
    sigma, eps = pkg.sigma_nm[0], pkg.epsilon_kjmol[0]
    d = pkg.positions_nm[:, None, :] - pkg.positions_nm[None, :, :]
    d -= box * np.round(d / box)
    r2 = (d**2).sum(-1)
    np.fill_diagonal(r2, np.inf)
    inside = r2 < cutoff_nm**2
    sr6 = np.where(inside, (sigma**2 / r2) ** 3, 0.0)
    e_shift = 4 * eps * ((sigma / cutoff_nm) ** 12 - (sigma / cutoff_nm) ** 6) if shift else 0.0
    pair_e = np.where(inside, 4 * eps * (sr6**2 - sr6) - e_shift, 0.0)
    f_over_r = np.where(inside, 24 * eps * (2 * sr6**2 - sr6) / r2, 0.0)
    forces = (f_over_r[:, :, None] * d).sum(axis=1)
    virial = 0.5 * np.where(inside, f_over_r * r2, 0.0).sum()  # diagonal: r2 = inf, f = 0
    return 0.5 * pair_e.sum(), forces, virial


@pytest.fixture(scope="module")
def argon() -> oracle.Package:
    return oracle.load_package(FIXTURES / "argon-864")


@pytest.mark.parametrize("mode", ["truncate", "potential-shift"])
def test_openmm_matches_numpy_bruteforce(argon, mode) -> None:
    system = oracle.lj_system(argon, 0.85, mode)
    energy, forces = oracle.evaluate(system, argon.positions_nm, argon.cell_nm)
    e_ref, f_ref, w_ref = numpy_lj(argon, 0.85, shift=(mode == "potential-shift"))
    assert energy == pytest.approx(e_ref, rel=1e-10)
    assert np.max(np.abs(forces - f_ref)) <= 1e-9 * np.sqrt(np.mean(f_ref**2))
    # finite-difference virial only for truncation-free smooth part: compare to analytic r.F
    if mode == "potential-shift":
        assert oracle.virial_trace_fd(system, argon) == pytest.approx(w_ref, rel=1e-5)


def test_dispersion_correction_matches_openmm(argon) -> None:
    """OpenMM's own NonbondedForce long-range correction equals the analytic formula."""
    def nonbonded(with_correction: bool) -> float:
        system = mm.System()
        for m in argon.masses_amu:
            system.addParticle(float(m))
        nb = mm.NonbondedForce()
        nb.setNonbondedMethod(mm.NonbondedForce.CutoffPeriodic)
        nb.setCutoffDistance(0.85)
        nb.setUseDispersionCorrection(with_correction)
        for s, e in zip(argon.sigma_nm, argon.epsilon_kjmol, strict=True):
            nb.addParticle(0.0, float(s), float(e))
        system.addForce(nb)
        system.setDefaultPeriodicBoxVectors(*(mm.Vec3(*row) for row in argon.cell_nm))
        return oracle.evaluate(system, argon.positions_nm, argon.cell_nm)[0]

    correction = nonbonded(True) - nonbonded(False)
    assert correction == pytest.approx(oracle.lj_dispersion_correction(argon, 0.85), rel=1e-9)


# ---------------------------------------------------------------------------------------------
# Version 1: molecular packages

K_E = 138.93545764438196  # e²N_A/(4πε₀) in kJ mol⁻¹ nm e⁻², spec/units.md §2


def test_water_terms_equal_a_numpy_hand_calculation() -> None:
    top = oracle.load_topology(FIXTURES / "water-2")
    assert top.excluded == [(0, 1), (0, 2), (1, 2), (3, 4), (3, 5), (4, 5)] and top.pairs14 == []
    terms = oracle.energy_terms(oracle.molecular_system(top), top.positions_nm)
    x = top.positions_nm
    bond = sum(0.5 * k * (np.linalg.norm(x[i] - x[j]) - r0) ** 2 for i, j, r0, k in top.bonds)
    angle = 0.0
    for i, j, k, theta0, kk in top.angles:
        u, v = x[i] - x[j], x[k] - x[j]
        theta = np.arccos(u @ v / np.linalg.norm(u) / np.linalg.norm(v))
        angle += 0.5 * kk * (theta - theta0) ** 2
    coulomb = lj = 0.0
    for i in range(3):
        for j in range(3, 6):
            r = np.linalg.norm(x[i] - x[j])
            coulomb += K_E * top.charges_e[i] * top.charges_e[j] / r
            sigma = 0.5 * (top.sigma_nm[i] + top.sigma_nm[j])  # Lorentz–Berthelot
            eps = np.sqrt(top.epsilon_kjmol[i] * top.epsilon_kjmol[j])
            lj += 4 * eps * ((sigma / r) ** 12 - (sigma / r) ** 6)
    assert terms["bond"] == pytest.approx(bond, rel=1e-10)
    assert terms["angle"] == pytest.approx(angle, rel=1e-10)
    assert terms["coulomb"] == pytest.approx(coulomb, rel=1e-10)
    assert terms["lj"] == pytest.approx(lj, rel=1e-10)
    assert terms["total"] == pytest.approx(bond + angle + coulomb + lj, rel=1e-10)


def test_nacl_pme_energy_gives_the_madelung_constant() -> None:
    top = oracle.load_topology(FIXTURES / "nacl-crystal")
    a = top.cell_nm[0, 0] / 2  # two conventional cells per edge
    r0 = a / 2  # nearest-neighbour distance
    system = oracle.molecular_system(top, cutoff_nm=0.55, ewald_tolerance=1e-10)
    terms = oracle.energy_terms(system, top.positions_nm, top.cell_nm)
    pairs = top.n_atoms // 2
    madelung = -terms["coulomb"] * r0 / (pairs * K_E)
    assert madelung == pytest.approx(1.747565, abs=2e-6)  # NaCl, referred to r0 (PLAN.md E2.3)


# ---------------------------------------------------------------------------------------------
# Spec 0.1.2: pair overrides (Kob-Andersen fixture; ADR 0015)


@pytest.fixture(scope="module")
def kob_andersen() -> oracle.Package:
    return oracle.load_package(FIXTURES / "kob-andersen-500")


def numpy_lj_pairs(pkg: oracle.Package, cutoff_nm: float, shift: bool) -> tuple[float, np.ndarray]:
    """Brute-force minimum-image LJ with per-pair σ, ε from the package's pair table."""
    box = pkg.cell_nm[0, 0]
    t = pkg.pairs.type_index
    sigma = pkg.pairs.sigma_nm[t[:, None], t[None, :]]
    eps = pkg.pairs.epsilon_kjmol[t[:, None], t[None, :]]
    d = pkg.positions_nm[:, None, :] - pkg.positions_nm[None, :, :]
    d -= box * np.round(d / box)
    r2 = (d**2).sum(-1)
    np.fill_diagonal(r2, np.inf)
    inside = r2 < cutoff_nm**2
    sr6 = np.where(inside, (sigma**2 / r2) ** 3, 0.0)
    e_shift = 4 * eps * ((sigma / cutoff_nm) ** 12 - (sigma / cutoff_nm) ** 6) if shift else 0.0
    pair_e = np.where(inside, 4 * eps * (sr6**2 - sr6) - e_shift, 0.0)
    f_over_r = np.where(inside, 24 * eps * (2 * sr6**2 - sr6) / r2, 0.0)
    return 0.5 * pair_e.sum(), (f_over_r[:, :, None] * d).sum(axis=1)


def test_kob_andersen_table_has_the_override(kob_andersen) -> None:
    p = kob_andersen.pairs
    assert p is not None
    a, b = p.type_index[0], p.type_index[-1]  # all A first, then all B
    assert p.sigma_nm[a, b] == p.sigma_nm[b, a] == pytest.approx(0.8 * 0.34, rel=1e-9)
    assert p.epsilon_kjmol[a, b] / p.epsilon_kjmol[a, a] == pytest.approx(1.5, rel=1e-12)
    assert p.sigma_nm[b, b] == pytest.approx(0.88 * 0.34, rel=1e-9)  # the rule, no override


@pytest.mark.parametrize("mode", ["truncate", "potential-shift"])
def test_pair_overrides_match_numpy_bruteforce(kob_andersen, mode) -> None:
    system = oracle.lj_system(kob_andersen, 0.85, mode)
    energy, forces = oracle.evaluate(system, kob_andersen.positions_nm, kob_andersen.cell_nm)
    e_ref, f_ref = numpy_lj_pairs(kob_andersen, 0.85, shift=(mode == "potential-shift"))
    assert energy == pytest.approx(e_ref, rel=1e-10)
    assert np.max(np.abs(forces - f_ref)) <= 1e-9 * np.sqrt(np.mean(f_ref**2))


def test_overrides_equal_to_the_rule_change_nothing(kob_andersen) -> None:
    """A1: a table filled by the combination rule gives the per-particle result."""
    import dataclasses

    rule_pkg = dataclasses.replace(kob_andersen, pairs=None)
    rule_table = oracle.pair_table(
        {
            "combination_rule": kob_andersen.combination_rule,
            "atom_types": {
                "A": {"sigma_nm": kob_andersen.sigma_nm[0], "epsilon_kjmol": kob_andersen.epsilon_kjmol[0]},
                "B": {"sigma_nm": kob_andersen.sigma_nm[-1], "epsilon_kjmol": kob_andersen.epsilon_kjmol[-1]},
            },
            "pair_overrides": [
                {
                    "types": ["A", "B"],
                    "sigma_nm": 0.5 * (kob_andersen.sigma_nm[0] + kob_andersen.sigma_nm[-1]),
                    "epsilon_kjmol": float(np.sqrt(kob_andersen.epsilon_kjmol[0] * kob_andersen.epsilon_kjmol[-1])),
                }
            ],
        },
        ["A"] * 400 + ["B"] * 100,
    )
    table_pkg = dataclasses.replace(kob_andersen, pairs=rule_table)
    e_rule, f_rule = oracle.evaluate(oracle.lj_system(rule_pkg, 0.85, "truncate"), rule_pkg.positions_nm, rule_pkg.cell_nm)
    e_tab, f_tab = oracle.evaluate(oracle.lj_system(table_pkg, 0.85, "truncate"), table_pkg.positions_nm, table_pkg.cell_nm)
    assert e_tab == pytest.approx(e_rule, rel=1e-12)
    assert np.max(np.abs(f_tab - f_rule)) <= 1e-12 * np.sqrt(np.mean(f_rule**2))


def test_type_pair_dispersion_correction(kob_andersen, argon) -> None:
    """A4: the analytic sum over type pairs (N_a N_b, as the engine's lj.rs) reduces to the
    single-type formula and agrees with OpenMM's long-range correction up to OpenMM's pair count.

    OpenMM's CustomNonbondedForce counts n_a(n_a + 1)/2 pairs within a class and n_a n_b across
    classes, then rescales the total to N²/2. For one type that is N²/2 as well; for several types
    it differs from N_a N_b by O(1/N). Here the convention is reproduced exactly.
    """
    assert oracle.lj_dispersion_correction_types(argon, 0.85) == pytest.approx(
        oracle.lj_dispersion_correction(argon, 0.85), rel=1e-12
    )
    pkg = kob_andersen

    def energy(with_correction: bool) -> float:
        system = oracle.lj_system(pkg, 0.85, "truncate")
        system.getForce(0).setUseLongRangeCorrection(with_correction)
        return oracle.evaluate(system, pkg.positions_nm, pkg.cell_nm)[0]

    correction = energy(True) - energy(False)
    analytic = oracle.lj_dispersion_correction_types(pkg, 0.85)
    p = pkg.pairs
    n = np.bincount(p.type_index).astype(float)
    x = p.sigma_nm / 0.85
    per_pair = p.epsilon_kjmol * p.sigma_nm**3 * (x**9 / 3.0 - x**3)
    total = n.sum()
    openmm_count = (np.outer(n, n) + np.diag(n)) * total / (total + 1.0)
    volume = abs(float(np.linalg.det(pkg.cell_nm)))
    openmm_convention = 8.0 / 3.0 * np.pi / volume * float((openmm_count * per_pair).sum())
    assert correction == pytest.approx(openmm_convention, rel=1e-6)
    assert analytic == pytest.approx(openmm_convention, rel=1e-3)  # the O(1/N) difference
    assert abs(analytic / correction - 1.0) > 1e-5  # ...which is real for two types


# ---------------------------------------------------------------------------------------------
# Spec 0.2.0: Drude particles (system-package.md §5.4) and the species ε scale (§5.5)
#
# The reference is a NumPy pair sum written from the spec's formula (charge sites p, c, D per atom,
# w, g = S or w, f = f_TT or 1), not from the oracle's split into plain Coulomb plus corrections.

REFERENCE = Path(__file__).resolve().parent / "reference" / "molecules"


def drude_emc_package(tmp: Path, *, n: int = 2, cell_nm: float | None = None, shift_nm=(0.0, 0.42, 0.25),
                      damped: bool = True, scale: float | None = 0.9, override: bool = False) -> Path:  # fmt: skip
    """`n` EMC of the oracle's reference molecule with a Drude particle on every heavy atom.

    PLACEHOLDERS for tests, not parameters: α = 1·10⁻³ nm³ on every heavy atom; k, m_D, a and the
    Tang–Toennies constants are OPLS&Pol's form constants as spec §5.4 lists them; the damping of the
    carbonyl O type and the scale 0.9 only exercise the code paths.
    """
    doc = json.loads((REFERENCE / "EMC" / "system.json").read_text())
    x = np.load(REFERENCE / "EMC" / "positions.npy")
    x = x - x.mean(axis=0)
    k = 418400.0
    q_dp = -np.sqrt(1e-3 * k / K_E)
    for atom in doc["molecule_types"]["EMC"]["atoms"]:
        if atom["element"] != "H":
            atom["drude"] = {"charge_e": q_dp, "k_kjmol_nm2": k, "mass_amu": 0.4, "thole_a": 2.6}
    ff = doc["forcefield"]
    ff["drude"] = {"thole_screening": "all-drude-pairs", "thole_cutoff_nm": 1.2, "damping": []}
    if damped:
        carbonyl_o = next(a["type"] for a in doc["molecule_types"]["EMC"]["atoms"] if a["name"] == "O02")
        ff["drude"]["damping"] = [{"form": "tang-toennies", "core_types": [carbonyl_o], "b_per_nm": 45.0,
                                   "c": 1.0, "order": 4}]  # fmt: skip
    if scale is not None:
        ff["lj_species_scale"] = [{"molecule_types": ["EMC", "EMC"], "epsilon_scale": scale}]
    if override:  # placeholder pair override (carbonyl C with ester O), only to exercise the type-table path
        types = {a["name"]: a["type"] for a in doc["molecule_types"]["EMC"]["atoms"]}
        ff["pair_overrides"] = [{"types": [types["C00"], types["O01"]], "sigma_nm": 0.31, "epsilon_kjmol": 0.4}]
    doc.update(spec_version="0.2.0", components=[{"molecule_type": "EMC", "count": n}], atom_count=n * len(x),
               cell_nm=None if cell_nm is None else (np.eye(3) * cell_nm).tolist(),
               periodicity=[cell_nm is not None] * 3)  # fmt: skip
    centre = 0.5 * (cell_nm or 0.0)
    pos = np.vstack([x + centre + m * np.asarray(shift_nm) for m in range(n)])
    d = tmp / f"drude-emc{n}-{cell_nm}-{damped}-{scale}-{override}.ucsys"
    d.mkdir()
    (d / "system.json").write_text(json.dumps(doc, indent=1))
    np.save(d / "positions.npy", pos)
    return d


def numpy_spec_energy(top: oracle.Topology, x: np.ndarray) -> dict[str, float]:
    """U_elec, U_spring and U_LJ of §5.2, §5.4, §5.5 by brute force, non-periodic."""
    dr = top.drude
    n0 = top.n_atoms
    pol = {} if dr is None else {int(a): k for k, a in enumerate(dr.atom)}
    w = {}
    for i, j in top.excluded:
        w[(min(i, j), max(i, j))] = 0.0
    for i, j in top.pairs14:
        w[(min(i, j), max(i, j))] = top.scale_14_coulomb

    def sites(i):
        out = [(x[i], top.charges_e[i], "p")]
        if i in pol:
            delta = -dr.charge_e[pol[i]]
            out += [(x[i], delta, "c"), (x[n0 + pol[i]], -delta, "D")]
        return out

    def f_tt(r):
        b, c, order = dr.damping
        return 1.0 - c * math.exp(-b * r) * sum((b * r) ** m / math.factorial(m) for m in range(order + 1))

    elec = lj = 0.0
    for i in range(n0):
        for j in range(i + 1, n0):
            wij = w.get((i, j), 1.0)
            both = i in pol and j in pol
            if both:
                ai, aj = (K_E * dr.charge_e[pol[t]] ** 2 / dr.k_kjmol_nm2[pol[t]] for t in (i, j))
                s = 0.5 * (dr.thole_a[pol[i]] + dr.thole_a[pol[j]]) / (ai * aj) ** (1 / 6)
                damped = dr.damping is not None and (dr.damped[pol[i]] or dr.damped[pol[j]])
            for ra, qa, ka in sites(i):
                for rb, qb, kb in sites(j):
                    r = float(np.linalg.norm(ra - rb))
                    if ka == "p" and kb == "p":
                        g = wij
                    elif ka == "p" or kb == "p":
                        g = wij * (f_tt(r) if both and damped and r < dr.thole_cutoff_nm else 1.0)
                    else:
                        g = 1.0 - (1.0 + 0.5 * s * r) * math.exp(-s * r) if r < dr.thole_cutoff_nm else wij
                    elec += K_E * g * qa * qb / r
            if (i, j) in w and w[(i, j)] == 0.0:
                continue
            if top.pairs is not None:  # the type table (pair_table, checked on Kob–Andersen above)
                a, b = top.pairs.type_index[i], top.pairs.type_index[j]
                sig, eps = top.pairs.sigma_nm[a, b], top.pairs.epsilon_kjmol[a, b]
            else:
                sig = math.sqrt(top.sigma_nm[i] * top.sigma_nm[j])  # geometric (OPLS)
                eps = math.sqrt(top.epsilon_kjmol[i] * top.epsilon_kjmol[j])
            if top.species_scale is not None:
                eps *= top.species_scale[top.molecule_type_index[i], top.molecule_type_index[j]]
            if (i, j) in w:
                eps *= top.scale_14_lj
            r = float(np.linalg.norm(x[i] - x[j]))
            lj += 4 * eps * ((sig / r) ** 12 - (sig / r) ** 6)
    spring = 0.0
    if dr is not None:
        d = x[n0:] - x[dr.atom]
        spring = float(0.5 * (dr.k_kjmol_nm2 * (d**2).sum(axis=1)).sum())
    return {"elec": elec, "spring": spring, "lj": lj}


def test_openmm_coulomb_constant_is_units_md() -> None:
    system = mm.System()
    nb = mm.NonbondedForce()
    for _ in range(2):
        system.addParticle(1.0)
        nb.addParticle(1.0, 1.0, 0.0)
    system.addForce(nb)
    energy, _ = oracle.evaluate(system, np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]]))
    assert energy == pytest.approx(oracle.COULOMB_KJMOL_NM, rel=1e-15) and oracle.COULOMB_KJMOL_NM == K_E


def test_spec_02_fixture_reads() -> None:
    top = oracle.load_topology(FIXTURES / "drude-li-water")
    dr = top.drude
    assert list(dr.atom) == [0, 3, 6] and top.n_particles == 10
    assert list(dr.damped) == [False, False, True] and dr.damping == (45.0, 1.0, 4)
    assert top.molecule_type_names == ("SPCFw", "Li+") and list(top.molecule_index) == [0, 0, 0, 1, 1, 1, 2]
    assert top.species_scale[0, 0] == 0.5 and top.species_scale[0, 1] == 1.0
    # Li⁺: α = 0.019 Å³ (the fixture's provenance)
    assert dr.alpha_nm3[2] == pytest.approx(0.019e-3, rel=1e-9)


def _random_drudes(top, seed, size=0.01):
    rng = np.random.default_rng(seed)
    return oracle.extended_positions(top, top.positions_nm, rng.normal(scale=size, size=(len(top.drude.atom), 3)))


@pytest.mark.parametrize("which", ["li-water", "emc2", "emc2-undamped-unscaled", "emc3", "emc2-override"])
def test_drude_energy_equals_the_spec_formula(tmp_path, which) -> None:
    if which == "li-water":
        top = oracle.load_topology(FIXTURES / "drude-li-water")
    else:
        n = 3 if which == "emc3" else 2
        plain = which.endswith("unscaled")
        top = oracle.load_topology(drude_emc_package(tmp_path, n=n, damped=not plain, scale=None if plain else 0.9,
                                                     override=which.endswith("override")))  # fmt: skip
        assert (top.pairs is not None) == which.endswith("override")
    x = _random_drudes(top, 7)
    terms = oracle.energy_terms(oracle.molecular_system(top), x)
    ref = numpy_spec_energy(top, x)
    elec = terms["coulomb"] + terms["thole"] + terms.get("tang_toennies", 0.0)
    assert elec == pytest.approx(ref["elec"], rel=1e-10, abs=1e-9)
    assert terms["drude_spring"] == pytest.approx(ref["spring"], rel=1e-12)
    assert terms["lj"] + terms["lj14"] == pytest.approx(ref["lj"], rel=1e-10, abs=1e-9)
    assert terms["thole"] != 0.0
    if top.drude.damping is not None:
        assert terms["tang_toennies"] != 0.0


def test_drude_forces_against_central_differences(tmp_path) -> None:
    top = oracle.load_topology(drude_emc_package(tmp_path, n=2))
    system = oracle.molecular_system(top)
    x = _random_drudes(top, 11)
    _, forces = oracle.evaluate(system, x)
    h = 1e-5
    rng = np.random.default_rng(3)
    worst = 0.0
    for p in [*rng.choice(top.n_atoms, 6, replace=False), *(top.n_atoms + rng.choice(len(top.drude.atom), 6, replace=False))]:
        for c in range(3):
            xp, xm = x.copy(), x.copy()
            xp[p, c] += h
            xm[p, c] -= h
            fd = -(oracle.evaluate(system, xp)[0] - oracle.evaluate(system, xm)[0]) / (2 * h)
            worst = max(worst, abs(fd - forces[p, c]))
    assert worst <= 1e-6 * np.abs(forces).max()


def test_drude_on_cores_is_the_permanent_charge_model(tmp_path) -> None:
    """With every Drude particle on its core, the energy is that of the q′ package without Drude particles
    (the dipole sites of an atom coincide and cancel; §5.4), and the spring and Thole terms vanish."""
    import dataclasses

    for top in (oracle.load_topology(FIXTURES / "drude-li-water"), oracle.load_topology(drude_emc_package(tmp_path))):
        t = oracle.energy_terms(oracle.molecular_system(top), oracle.extended_positions(top, top.positions_nm))
        fixed = dataclasses.replace(top, drude=None)
        f = oracle.energy_terms(oracle.molecular_system(fixed), top.positions_nm)
        assert t["coulomb"] + t["thole"] + t.get("tang_toennies", 0.0) == pytest.approx(f["coulomb"], rel=1e-10)
        assert t["drude_spring"] == 0.0 and abs(t["thole"]) < 1e-9 * abs(f["coulomb"])
        for term in ("bond", "angle", "dihedral", "improper", "lj", "lj14"):
            assert t[term] == pytest.approx(f[term], rel=1e-13, abs=1e-12)


def test_species_scale_tail_and_unscaled_reduction(tmp_path) -> None:
    top = oracle.load_topology(drude_emc_package(tmp_path, n=3, cell_nm=3.0))
    rc = 1.2
    # by hand: every pair of atoms of the three molecules, ε × 0.9, N_a N_b over atoms
    sig = np.sqrt(np.outer(top.sigma_nm, top.sigma_nm))
    eps = 0.9 * np.sqrt(np.outer(top.epsilon_kjmol, top.epsilon_kjmol))
    xx = sig / rc
    ref = 8.0 / 3.0 * np.pi / 27.0 * float((eps * sig**3 * (xx**9 / 3 - xx**3)).sum())
    assert oracle.lj_tail_energy(top, rc) == pytest.approx(ref, rel=1e-12)
    import dataclasses

    unscaled = dataclasses.replace(top, species_scale=None)
    pkg = oracle.Package(top.name, top.positions_nm, top.cell_nm, top.masses_amu, top.charges_e, top.sigma_nm,
                         top.epsilon_kjmol, top.combination_rule, top.pairs)  # fmt: skip
    assert oracle.lj_tail_energy(unscaled, rc) == pytest.approx(oracle.lj_dispersion_correction_types(pkg, rc), rel=1e-12)
    assert oracle.lj_tail_energy(top, rc, top.cell_nm * 1.1) == pytest.approx(ref / 1.1**3, rel=1e-12)


def test_periodic_drude_dimer_matches_the_cluster(tmp_path) -> None:
    """PME in a 6 nm box against the same dimer without a box: equal up to the periodic images
    (neutral molecules, far below 0.05 kJ/mol here)."""
    per = oracle.load_topology(drude_emc_package(tmp_path, n=2, cell_nm=6.0))
    iso = oracle.load_topology(drude_emc_package(tmp_path, n=2))
    d = np.random.default_rng(5).normal(scale=0.01, size=(len(per.drude.atom), 3))
    tp = oracle.energy_terms(oracle.molecular_system(per, cutoff_nm=2.9, ewald_tolerance=1e-8),
                             oracle.extended_positions(per, per.positions_nm, d), per.cell_nm)  # fmt: skip
    ti = oracle.energy_terms(oracle.molecular_system(iso), oracle.extended_positions(iso, iso.positions_nm, d))
    for term in ("coulomb", "thole", "tang_toennies", "drude_spring", "lj", "lj14", "bond"):
        assert tp[term] == pytest.approx(ti[term], abs=0.05), term
    assert tp["thole"] == pytest.approx(ti["thole"], rel=1e-10)  # within the 1.2 nm cutoff, image-free


def test_fixed_charge_systems_unchanged() -> None:
    """Version 1 references still hold: the molecule references were made before spec 0.2 support."""
    for name in ("EMC", "EC"):
        top = oracle.load_topology(REFERENCE / name)
        ref = json.loads((REFERENCE / name / "terms.json").read_text())["terms_kjmol"]
        got = oracle.energy_terms(oracle.molecular_system(top), top.positions_nm)
        for term, value in ref.items():
            assert got[term] == pytest.approx(value, rel=1e-12, abs=1e-12), (name, term)
        assert set(got) == set(ref)


def test_periodic_drude_on_cores_is_the_permanent_charge_model(tmp_path) -> None:
    """The same with PME: the core–own-Drude exclusion at r = 0 is handled exactly."""
    import dataclasses

    top = oracle.load_topology(drude_emc_package(tmp_path, n=2, cell_nm=3.0))
    t = oracle.energy_terms(oracle.molecular_system(top, cutoff_nm=1.2), oracle.extended_positions(top, top.positions_nm),
                            top.cell_nm)  # fmt: skip
    f = oracle.energy_terms(oracle.molecular_system(dataclasses.replace(top, drude=None), cutoff_nm=1.2),
                            top.positions_nm, top.cell_nm)  # fmt: skip
    assert t["coulomb"] + t["thole"] + t["tang_toennies"] == pytest.approx(f["coulomb"], rel=1e-9)


ENGINE = os.environ.get("UCMD_DRUDE_ENGINE")  # a `ucmd` with Drude single points (ucmd-engine eb50e42 or later)
CONFORMANCE_ENERGY, CONFORMANCE_FORCE = 1e-6, 1e-5  # relative; the bridge's start-up check (bridge README)


def engine_singlepoint(pkg: Path, x: np.ndarray, providers: str, work: Path) -> tuple[dict, np.ndarray]:
    import shutil
    import subprocess

    work.mkdir()
    shutil.copytree(pkg, work / "system.ucsys")
    np.save(work / "x.npy", x)
    (work / "run.toml").write_text(
        'spec_version = "0.2.0"\nsystem = "system.ucsys"\ntitle = "oracle conformance"\n\n[run]\n'
        'integrator = "velocity-verlet"\ntimestep_fs = 1.0\nsteps = 0\nseed = 1\n\n[[providers]]\n'
        f'kind = "force-field"\n{providers}\n\n[drude]\n'
    )
    out = subprocess.run([ENGINE, "singlepoint", "run.toml", "--positions", "x.npy", "--particle-forces", "f.npy"],
                         cwd=work, capture_output=True, text=True, check=True)  # fmt: skip
    return json.loads(out.stdout), np.load(work / "f.npy")


@pytest.mark.skipif(ENGINE is None, reason="set UCMD_DRUDE_ENGINE to a ucmd binary with Drude single points")
@pytest.mark.parametrize(
    "case",
    ["li-water-direct", "emc2-pme-tail", "emc2-pme", "emc3-pme-undamped-unscaled", "emc2-pme-override-tail"],
)
def test_oracle_matches_ucmd_singlepoint(tmp_path, case) -> None:
    """Term by term against the engine (an independent implementation in Rust, ucmd-engine docs/drude.md),
    random Drude displacements of 0.01 nm. The engine's `lj` includes the tail correction."""
    if case == "li-water-direct":
        pkg, rc, tail, providers = FIXTURES / "drude-li-water", None, False, 'coulomb = "direct"'
    else:
        n = 3 if case.startswith("emc3") else 2
        plain = case.endswith("unscaled")
        pkg = drude_emc_package(tmp_path, n=n, cell_nm=3.0, damped=not plain, scale=None if plain else 0.9,
                                override="override" in case)  # fmt: skip
        rc, tail = 1.2, case.endswith("tail")
        providers = (f'cutoff_nm = {rc}\ncoulomb = "pme"\newald_tolerance = 1e-6\n'
                     f'dispersion_correction = {str(tail).lower()}\nneighbor_skin_nm = 0.1')  # fmt: skip
    top = oracle.load_topology(pkg)
    x = _random_drudes(top, 13)
    report, f_engine = engine_singlepoint(pkg, x, providers, tmp_path / "engine")
    system = oracle.molecular_system(top, cutoff_nm=rc, ewald_tolerance=1e-6)
    terms = oracle.energy_terms(system, x, top.cell_nm)
    if tail:
        terms["lj"] += oracle.lj_tail_energy(top, rc)
        terms["total"] += oracle.lj_tail_energy(top, rc)
    _, forces = oracle.evaluate(system, x, top.cell_nm)
    eng = report["energy_terms_kjmol"]
    scale = max(abs(v) for v in eng.values())
    for name, value in eng.items():
        assert terms.get(name, 0.0) == pytest.approx(value, abs=CONFORMANCE_ENERGY * scale), name
    assert terms["total"] == pytest.approx(report["energy_kjmol"], rel=CONFORMANCE_ENERGY)
    assert np.abs(forces - f_engine).max() <= CONFORMANCE_FORCE * np.abs(f_engine).max()
