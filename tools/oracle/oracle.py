"""OpenMM oracle: reference energies and forces for UnitcellMD system packages.

Validation only; never a runtime dependency (PLAN.md §2.1). Converts a spec 0.1 system package (0.1.2 with pair overrides)
into an OpenMM System and evaluates it with the double-precision Reference platform.

- Version 0 (`load_package`, `lj_system`) covers Phase 0 and E1: Lennard-Jones with the cutoff
  modes of the engine's LJ provider.
- Version 1 (`load_topology`, `molecular_system`, `energy_terms`) covers molecular packages:
  every bonded form of the spec, exclusions and 1-4 pairs by shortest bond path, both
  combination rules, and Coulomb without cutoff or with PME. Energies come per term, in the
  same split that OpenMM's own GROMACS reader produces, for term-by-term comparisons
  (PLAN.md E2.1, E2.2, B1 gate).
- Version 2 (the same functions) reads spec 0.2 packages: Drude particles (system-package.md §5.4) and the
  species ε scale K_LJ (§5.5). A polarizable package becomes a System of atoms then Drude particles (the
  extended order of §4), its electrostatics split as §5.4 "Periodic systems" describes: plain Coulomb of all
  charge sites (`coulomb`), the spring (`drude_spring`), and the short-range Thole and Tang–Toennies
  corrections (`thole`, `tang_toennies`), the same split as the engine's `ucmd singlepoint` report.

Units are the same as the spec's (nm, kJ/mol, amu), so no conversion happens here.
"""

from __future__ import annotations

import json
import math
from dataclasses import dataclass
from pathlib import Path
from typing import Literal

import numpy as np
import openmm as mm
from openmm import unit

CutoffMode = Literal["truncate", "potential-shift"]


@dataclass(frozen=True)
class Package:
    """The parts of a system package the oracle needs, expanded to per-atom arrays."""

    name: str
    positions_nm: np.ndarray  # (N, 3)
    cell_nm: np.ndarray | None  # (3, 3) rows = a, b, c
    masses_amu: np.ndarray
    charges_e: np.ndarray
    sigma_nm: np.ndarray
    epsilon_kjmol: np.ndarray
    combination_rule: str
    pairs: PairTable | None = None  # only when the package has pair overrides (spec 0.1.2)

    @property
    def n_atoms(self) -> int:
        return len(self.masses_amu)


@dataclass(frozen=True)
class PairTable:
    """LJ parameters per type pair, for packages with `pair_overrides` (spec 0.1.2, §5.2).

    `sigma_nm[a, b]` and `epsilon_kjmol[a, b]` are the override where one is given, else the
    combination rule; `type_index[i]` is atom i's row.
    """

    type_index: np.ndarray  # (N,) int
    sigma_nm: np.ndarray  # (T, T), symmetric
    epsilon_kjmol: np.ndarray  # (T, T), symmetric


def combine(rule: str, s1: float, e1: float, s2: float, e2: float) -> tuple[float, float]:
    """σ_ij, ε_ij from the combination rule (spec §5.2)."""
    sigma = math.sqrt(s1 * s2) if rule == "geometric" else 0.5 * (s1 + s2)
    return sigma, math.sqrt(e1 * e2)


def pair_table(ff: dict, atom_types: list[str]) -> PairTable | None:
    """The type-pair table of a force-field block, or None without overrides."""
    overrides = ff.get("pair_overrides", [])
    if not overrides:
        return None
    names = sorted(ff["atom_types"])
    row = {t: k for k, t in enumerate(names)}
    lj = [ff["atom_types"][t] for t in names]
    n = len(names)
    sigma, epsilon = np.zeros((n, n)), np.zeros((n, n))
    for a in range(n):
        for b in range(n):
            sigma[a, b], epsilon[a, b] = combine(
                ff["combination_rule"],
                lj[a]["sigma_nm"], lj[a]["epsilon_kjmol"], lj[b]["sigma_nm"], lj[b]["epsilon_kjmol"],
            )
    for o in overrides:
        a, b = (row[t] for t in o["types"])
        sigma[a, b] = sigma[b, a] = o["sigma_nm"]
        epsilon[a, b] = epsilon[b, a] = o["epsilon_kjmol"]
    return PairTable(np.array([row[t] for t in atom_types]), sigma, epsilon)


def _lj_nonbonded(
    rule: str,
    sigma,
    epsilon,
    pairs: PairTable | None,
    shift: bool,
    species: tuple[np.ndarray, np.ndarray] | None = None,
) -> mm.CustomNonbondedForce:
    """The LJ CustomNonbondedForce: per-particle mixing, or per-type tables with overrides.

    `species` = (molecule-type index per particle, K_LJ matrix) multiplies ε_ij by K(m_i, m_j)
    (spec 0.2.0, §5.5); the shift term is scaled with it.
    """
    tail = " - 4*eps*((sig/rc)^12-(sig/rc)^6)" if shift else ""
    kfac = "kscale(m1, m2)*" if species is not None else ""
    if pairs is None:
        mix = (
            f"sig=sqrt(sig1*sig2); eps={kfac}sqrt(eps1*eps2)"
            if rule == "geometric"
            else f"sig=0.5*(sig1+sig2); eps={kfac}sqrt(eps1*eps2)"
        )
        force = mm.CustomNonbondedForce(f"4*eps*((sig/r)^12-(sig/r)^6){tail}; {mix}")
        force.addPerParticleParameter("sig")
        force.addPerParticleParameter("eps")
        rows = [[float(s), float(e)] for s, e in zip(sigma, epsilon, strict=True)]
    else:
        n = len(pairs.sigma_nm)
        force = mm.CustomNonbondedForce(
            f"4*eps*((sig/r)^12-(sig/r)^6){tail}; sig=sigt(t1, t2); eps={kfac}epst(t1, t2)"
        )
        # Discrete2DFunction values run with the first index fastest; the tables are symmetric.
        force.addTabulatedFunction("sigt", mm.Discrete2DFunction(n, n, pairs.sigma_nm.T.ravel().tolist()))
        force.addTabulatedFunction("epst", mm.Discrete2DFunction(n, n, pairs.epsilon_kjmol.T.ravel().tolist()))
        force.addPerParticleParameter("t")
        rows = [[float(t)] for t in pairs.type_index]
    if species is not None:
        mtype, k = species
        nk = len(k)
        force.addTabulatedFunction("kscale", mm.Discrete2DFunction(nk, nk, np.asarray(k).T.ravel().tolist()))
        force.addPerParticleParameter("m")
        rows = [[*row, float(m)] for row, m in zip(rows, mtype, strict=True)]
    for row in rows:
        force.addParticle(row)
    return force


def load_package(path: Path | str) -> Package:
    """Read a parameterized package without bonds (enough for LJ / point-charge references)."""
    path = Path(path)
    doc = json.loads((path / "system.json").read_text(encoding="utf-8"))
    if doc.get("spec_version", "").split(".")[:2] != ["0", "1"]:
        raise ValueError(f"oracle v0 reads spec 0.1 packages, got {doc.get('spec_version')}")
    ff = doc.get("forcefield")
    if ff is None:
        raise ValueError("the oracle needs a parameterized package")
    masses, charges, sigma, epsilon, types = [], [], [], [], []
    for component in doc["components"]:
        mtype = doc["molecule_types"][component["molecule_type"]]
        if mtype["bonds"]:
            raise NotImplementedError("bonded systems arrive in E2")
        for _ in range(component["count"]):
            for atom in mtype["atoms"]:
                lj = ff["atom_types"][atom["type"]]
                types.append(atom["type"])
                masses.append(atom["mass_amu"])
                charges.append(atom["charge_e"])
                sigma.append(lj["sigma_nm"])
                epsilon.append(lj["epsilon_kjmol"])
    cell = None if doc["cell_nm"] is None else np.array(doc["cell_nm"], dtype=float)
    return Package(
        doc["name"],
        np.load(path / "positions.npy"),
        cell,
        np.array(masses),
        np.array(charges),
        np.array(sigma),
        np.array(epsilon),
        ff["combination_rule"],
        pair_table(ff, types),
    )


def lj_system(pkg: Package, cutoff_nm: float, mode: CutoffMode) -> mm.System:
    """OpenMM System with Lennard-Jones only, via CustomNonbondedForce (exact mixing rule and mode)."""
    if np.any(pkg.charges_e != 0):
        raise NotImplementedError("charged periodic systems need PME (E2)")
    system = mm.System()
    for mass in pkg.masses_amu:
        system.addParticle(float(mass))
    force = _lj_nonbonded(
        pkg.combination_rule, pkg.sigma_nm, pkg.epsilon_kjmol, pkg.pairs, mode == "potential-shift"
    )
    force.addGlobalParameter("rc", cutoff_nm)
    force.setCutoffDistance(cutoff_nm)
    if pkg.cell_nm is None:
        force.setNonbondedMethod(mm.CustomNonbondedForce.CutoffNonPeriodic)
    else:
        force.setNonbondedMethod(mm.CustomNonbondedForce.CutoffPeriodic)
        system.setDefaultPeriodicBoxVectors(*(mm.Vec3(*row) for row in pkg.cell_nm))
    force.setUseLongRangeCorrection(False)
    system.addForce(force)
    return system


def evaluate(system: mm.System, positions_nm: np.ndarray, cell_nm: np.ndarray | None = None) -> tuple[float, np.ndarray]:
    """Potential energy (kJ/mol) and forces (kJ mol-1 nm-1) on the Reference platform."""
    context = mm.Context(system, mm.VerletIntegrator(0.001), mm.Platform.getPlatformByName("Reference"))
    if cell_nm is not None:
        context.setPeriodicBoxVectors(*(mm.Vec3(*row) for row in cell_nm))
    context.setPositions(positions_nm)
    state = context.getState(getEnergy=True, getForces=True)
    energy = state.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
    forces = state.getForces(asNumpy=True).value_in_unit(unit.kilojoule_per_mole / unit.nanometer)
    return float(energy), np.asarray(forces)


def virial_trace_fd(system: mm.System, pkg: Package, strain: float = 1e-6) -> float:
    """tr W = -dE/d(eps) under isotropic strain r -> (1+eps) r, h -> (1+eps) h (units.md §4)."""
    energies = []
    for sign in (+1, -1):
        scale = 1.0 + sign * strain
        cell = None if pkg.cell_nm is None else pkg.cell_nm * scale
        energies.append(evaluate(system, pkg.positions_nm * scale, cell)[0])
    return -(energies[0] - energies[1]) / (2 * strain)


def lj_dispersion_correction(pkg: Package, cutoff_nm: float) -> float:
    """Analytic long-range LJ energy beyond rc for a single atom type (kJ/mol)."""
    if len(set(zip(pkg.sigma_nm, pkg.epsilon_kjmol, strict=True))) != 1 or pkg.cell_nm is None:
        raise NotImplementedError("single atom type in a periodic box only")
    sigma, epsilon = pkg.sigma_nm[0], pkg.epsilon_kjmol[0]
    volume = abs(float(np.linalg.det(pkg.cell_nm)))
    x = sigma / cutoff_nm
    n = pkg.n_atoms
    return 8.0 / 3.0 * math.pi * n * n / volume * epsilon * sigma**3 * (x**9 / 3.0 - x**3)


def lj_dispersion_correction_types(pkg: Package, cutoff_nm: float) -> float:
    """Analytic long-range LJ energy beyond rc, summed over type pairs (kJ/mol).

    E = (8π/3V) Σ_a Σ_b N_a N_b ε_ab σ_ab³ [(σ_ab/rc)⁹/3 − (σ_ab/rc)³], with the pair overrides
    (spec 0.1.2) where the package has them. One type gives `lj_dispersion_correction`.
    """
    if pkg.cell_nm is None:
        raise NotImplementedError("periodic box only")
    keys = list(zip(pkg.sigma_nm, pkg.epsilon_kjmol, strict=True))
    if pkg.pairs is None:
        index = {k: n for n, k in enumerate(dict.fromkeys(keys))}
        types = np.array([index[k] for k in keys])
        per_type = list(index)
        sig = np.array([[combine(pkg.combination_rule, a[0], a[1], b[0], b[1])[0] for b in per_type] for a in per_type])
        eps = np.array([[combine(pkg.combination_rule, a[0], a[1], b[0], b[1])[1] for b in per_type] for a in per_type])
    else:
        types, sig, eps = pkg.pairs.type_index, pkg.pairs.sigma_nm, pkg.pairs.epsilon_kjmol
    counts = np.bincount(types, minlength=len(sig)).astype(float)
    volume = abs(float(np.linalg.det(pkg.cell_nm)))
    x = sig / cutoff_nm
    per_pair = eps * sig**3 * (x**9 / 3.0 - x**3)
    return 8.0 / 3.0 * math.pi / volume * float(counts @ per_pair @ counts)


# ---------------------------------------------------------------------------------------------
# Version 1: molecular packages

TERMS = {1: "bond", 2: "angle", 3: "dihedral", 4: "improper", 5: "coulomb", 6: "lj", 7: "lj14"}
"""Force groups. `coulomb` includes the scaled 1-4 Coulomb pairs; `lj14` holds the 1-4 LJ pairs."""


@dataclass(frozen=True)
class Topology:
    """A spec v0.1 package expanded to global atom indices."""

    name: str
    positions_nm: np.ndarray
    cell_nm: np.ndarray | None
    masses_amu: np.ndarray
    charges_e: np.ndarray
    sigma_nm: np.ndarray
    epsilon_kjmol: np.ndarray
    combination_rule: str
    scale_14_lj: float
    scale_14_coulomb: float
    bonds: list[tuple[int, int, float, float]]
    angles: list[tuple[int, int, int, float, float]]
    periodic: list[tuple[int, int, int, int, int, float, float]]
    rb: list[tuple[int, int, int, int, tuple[float, ...]]]
    improper_periodic: list[tuple[int, int, int, int, int, float, float]]
    improper_harmonic: list[tuple[int, int, int, int, float, float]]
    excluded: list[tuple[int, int]]
    pairs14: list[tuple[int, int]]
    constraints: list[tuple[int, int, float]]
    pairs: PairTable | None = None  # only with pair overrides (spec 0.1.2)
    drude: Drude | None = None  # only with Drude particles (spec 0.2.0, §5.4)
    molecule_index: np.ndarray | None = None  # (N,) instance number of each atom's molecule, 0, 1, …
    molecule_type_index: np.ndarray | None = None  # (N,) index into molecule_type_names
    molecule_type_names: tuple[str, ...] = ()
    species_scale: np.ndarray | None = None  # (M, M) K_LJ by molecule type (spec 0.2.0, §5.5); None: all 1

    @property
    def n_atoms(self) -> int:
        return len(self.masses_amu)

    @property
    def n_particles(self) -> int:
        """Atoms plus Drude particles (the extended order, system-package.md §4)."""
        return self.n_atoms + (0 if self.drude is None else len(self.drude.atom))


@dataclass(frozen=True)
class Drude:
    """The Drude particles of a package (system-package.md §5.4), in the extended order.

    Particle `n_atoms + k` is the Drude particle of atom `atom[k]`; `atom` increases. Charges in e,
    k in kJ mol⁻¹ nm⁻², masses in amu, lengths in nm.
    """

    atom: np.ndarray  # (P,) int
    charge_e: np.ndarray  # (P,) q_DP
    k_kjmol_nm2: np.ndarray  # (P,)
    mass_amu: np.ndarray  # (P,)
    thole_a: np.ndarray  # (P,)
    damped: np.ndarray  # (P,) bool: the atom's type is in a `damping` entry
    thole_cutoff_nm: float
    damping: tuple[float, float, int] | None  # (b_per_nm, c, order) of the entries; None without damping

    @property
    def alpha_nm3(self) -> np.ndarray:
        """α = k_e q_DP² / k (units.md §5)."""
        return COULOMB_KJMOL_NM * self.charge_e**2 / self.k_kjmol_nm2


COULOMB_KJMOL_NM = 138.93545764438196
"""k_e = e²N_A/(4πε₀), spec/units.md §2 (CODATA 2018). OpenMM 8.6.1's NonbondedForce uses the same value
to 1e-16 (test_oracle.py checks it), so the custom Drude terms and the plain Coulomb sum agree."""


def _graph_distances(n: int, bonds: list[list[int]], limit: int = 3) -> dict[tuple[int, int], int]:
    """Shortest bond-path distance ≤ limit for every connected pair (i < j) of one molecule."""
    neighbours: list[list[int]] = [[] for _ in range(n)]
    for i, j in bonds:
        neighbours[i].append(j)
        neighbours[j].append(i)
    out: dict[tuple[int, int], int] = {}
    for start in range(n):
        depth = {start: 0}
        frontier = [start]
        for d in range(1, limit + 1):
            nxt = []
            for a in frontier:
                for b in neighbours[a]:
                    if b not in depth:
                        depth[b] = d
                        nxt.append(b)
            frontier = nxt
        for b, d in depth.items():
            if b > start:
                out[(start, b)] = d
    return out


def load_topology(path: Path | str) -> Topology:
    """Read a parameterized spec 0.1 or 0.2 package with all its bonded terms (0.2: Drude, K_LJ)."""
    path = Path(path)
    doc = json.loads((path / "system.json").read_text(encoding="utf-8"))
    return topology_from_document(doc, np.load(path / "positions.npy"))


def topology_from_document(doc: dict, positions_nm: np.ndarray) -> Topology:
    """`load_topology` for a `system.json` document already in memory."""
    if doc.get("spec_version", "").split(".")[:2] not in (["0", "1"], ["0", "2"]):
        raise ValueError(f"the oracle reads spec 0.1 and 0.2 packages, got {doc.get('spec_version')}")
    ff = doc.get("forcefield")
    if ff is None:
        raise ValueError("the oracle needs a parameterized package")
    masses, charges, sigma, epsilon, types = [], [], [], [], []
    bonds, angles, periodic, rb, imp_p, imp_h, excluded, pairs14, constraints = ([] for _ in range(9))
    mol_index, mol_type = [], []
    type_names = list(doc["molecule_types"])
    drude_rows: list[tuple[int, dict, str]] = []
    offset = 0
    instance = 0
    for component in doc["components"]:
        mtype = doc["molecule_types"][component["molecule_type"]]
        n = len(mtype["atoms"])
        distances = _graph_distances(n, [b["atoms"] for b in mtype["bonds"]])
        for _ in range(component["count"]):
            for k, atom in enumerate(mtype["atoms"]):
                lj = ff["atom_types"][atom["type"]]
                types.append(atom["type"])
                masses.append(atom["mass_amu"])
                charges.append(atom["charge_e"])
                sigma.append(lj["sigma_nm"])
                epsilon.append(lj["epsilon_kjmol"])
                mol_index.append(instance)
                mol_type.append(type_names.index(component["molecule_type"]))
                if "drude" in atom:
                    drude_rows.append((offset + k, atom["drude"], atom["type"]))
            instance += 1
            o = offset
            for b in mtype["bonds"]:
                if b["form"] != "harmonic":
                    raise ValueError(f"bond form {b['form']}")
                i, j = b["atoms"]
                bonds.append((o + i, o + j, b["params"]["r0_nm"], b["params"]["k_kjmol_nm2"]))
            for a in mtype.get("angles", []):
                i, j, k = a["atoms"]
                p = a["params"]
                angles.append((o + i, o + j, o + k, math.radians(p["theta0_deg"]), p["k_kjmol_rad2"]))
            for d in mtype.get("dihedrals", []):
                i, j, k, m = (o + x for x in d["atoms"])
                p = d["params"]
                if d["form"] == "periodic":
                    periodic.append((i, j, k, m, int(p["n"]), math.radians(p["phi0_deg"]), p["k_kjmol"]))
                elif d["form"] == "ryckaert-bellemans":
                    rb.append((i, j, k, m, tuple(p[f"c{c}_kjmol"] for c in range(6))))
                elif d["form"] == "opls-fourier":
                    # ½[V1(1+cos φ) + V2(1−cos 2φ) + V3(1+cos 3φ) + V4(1−cos 4φ)] as periodic terms
                    for nn, key, phase in ((1, "v1_kjmol", 0.0), (2, "v2_kjmol", math.pi),
                                           (3, "v3_kjmol", 0.0), (4, "v4_kjmol", math.pi)):
                        periodic.append((i, j, k, m, nn, phase, 0.5 * p[key]))
                else:
                    raise ValueError(f"dihedral form {d['form']}")
            for d in mtype.get("impropers", []):
                i, j, k, m = (o + x for x in d["atoms"])
                p = d["params"]
                if d["form"] == "periodic":
                    imp_p.append((i, j, k, m, int(p["n"]), math.radians(p["phi0_deg"]), p["k_kjmol"]))
                elif d["form"] == "harmonic":
                    imp_h.append((i, j, k, m, math.radians(p["xi0_deg"]), p["k_kjmol_rad2"]))
                else:
                    raise ValueError(f"improper form {d['form']}")
            for (i, j), dist in distances.items():
                (excluded if dist <= 2 else pairs14).append((o + i, o + j))
            for c in mtype.get("constraints", []):
                i, j = c["atoms"]
                constraints.append((o + i, o + j, c["length_nm"]))
            offset += n
    cell = None if doc["cell_nm"] is None else np.array(doc["cell_nm"], dtype=float)
    return Topology(
        doc["name"], np.asarray(positions_nm, dtype=float), cell, np.array(masses), np.array(charges),
        np.array(sigma), np.array(epsilon), ff["combination_rule"], float(ff["scale_14_lj"]),
        float(ff["scale_14_coulomb"]), bonds, angles, periodic, rb, imp_p, imp_h, excluded,
        pairs14, constraints, pair_table(ff, types), _drude(ff, drude_rows),
        np.array(mol_index, dtype=int), np.array(mol_type, dtype=int), tuple(type_names),
        _species_scale(ff, type_names),
    )


def _drude(ff: dict, rows: list[tuple[int, dict, str]]) -> Drude | None:
    """The Drude particles of the atoms that carry a `drude` block (§5.4), or None."""
    settings = ff.get("drude")
    if not rows:
        if settings is not None:
            raise ValueError("forcefield.drude without any atom with a drude block (E_DRUDE)")
        return None
    if settings is None:
        raise ValueError("atoms with drude blocks but no forcefield.drude (E_DRUDE)")
    if settings["thole_screening"] != "all-drude-pairs":
        raise ValueError(f"thole_screening {settings['thole_screening']!r}")
    entries = settings.get("damping", [])
    damped_types: set[str] = set()
    forms = set()
    for e in entries:
        if e["form"] != "tang-toennies":
            raise ValueError(f"damping form {e['form']!r}")
        forms.add((float(e["b_per_nm"]), float(e["c"]), int(e["order"])))
        damped_types.update(e["core_types"])
    if len(forms) > 1:
        raise ValueError("damping entries with different parameters (spec 0.2.0 defines no rule, E_DRUDE)")
    return Drude(
        atom=np.array([i for i, _, _ in rows], dtype=int),
        charge_e=np.array([float(d["charge_e"]) for _, d, _ in rows]),
        k_kjmol_nm2=np.array([float(d["k_kjmol_nm2"]) for _, d, _ in rows]),
        mass_amu=np.array([float(d["mass_amu"]) for _, d, _ in rows]),
        thole_a=np.array([float(d["thole_a"]) for _, d, _ in rows]),
        damped=np.array([t in damped_types for _, _, t in rows], dtype=bool),
        thole_cutoff_nm=float(settings["thole_cutoff_nm"]),
        damping=forms.pop() if forms else None,
    )


def _species_scale(ff: dict, type_names: list[str]) -> np.ndarray | None:
    """K_LJ by molecule-type pair (§5.5), 1 where not listed; None without `lj_species_scale`."""
    items = ff.get("lj_species_scale", [])
    if not items:
        return None
    k = np.ones((len(type_names), len(type_names)))
    for item in items:
        a, b = (type_names.index(t) for t in item["molecule_types"])
        k[a, b] = k[b, a] = float(item["epsilon_scale"])
    return k


def _mix(top: Topology, i: int, j: int) -> tuple[float, float]:
    """σ_ij, ε_ij of atoms i and j: the pair override if there is one, else the rule; ε times the
    species scale K_LJ of their molecule types (spec 0.2.0, §5.5)."""
    if top.pairs is not None:
        a, b = top.pairs.type_index[i], top.pairs.type_index[j]
        sigma, epsilon = float(top.pairs.sigma_nm[a, b]), float(top.pairs.epsilon_kjmol[a, b])
    else:
        sigma, epsilon = combine(
            top.combination_rule, top.sigma_nm[i], top.epsilon_kjmol[i], top.sigma_nm[j], top.epsilon_kjmol[j]
        )
    if top.species_scale is not None:
        assert top.molecule_type_index is not None
        epsilon *= float(top.species_scale[top.molecule_type_index[i], top.molecule_type_index[j]])
    return sigma, epsilon


DRUDE_TERMS = {8: "drude_spring", 9: "thole", 10: "tang_toennies"}
"""Force groups of a polarizable package, next to `TERMS` (whose `coulomb` then holds the plain Coulomb sum of
every charge site): the springs ½ k d², and the short-range corrections of §5.4 "Periodic systems",
k_e δ δ (S − w)/r and k_e w (q′δ + δq′)(f_TT − 1)/r within `thole_cutoff_nm`. The engine's report has the same
four terms (`coulomb`, `drude_spring`, `thole`, `tang_toennies`; ucmd-engine docs/drude.md)."""


def extended_positions(top: Topology, atom_positions_nm: np.ndarray, displacement_nm: np.ndarray | None = None) -> np.ndarray:
    """Positions of all particles (atoms, then Drude particles at core + displacement; zero by default)."""
    x = np.asarray(atom_positions_nm, dtype=float)
    if top.drude is None:
        return x.copy()
    d = np.zeros((len(top.drude.atom), 3)) if displacement_nm is None else np.asarray(displacement_nm, dtype=float)
    return np.vstack([x, x[top.drude.atom] + d])


def molecular_system(
    top: Topology,
    *,
    cutoff_nm: float | None = None,
    lj_mode: CutoffMode = "truncate",
    ewald_tolerance: float = 1e-6,
    pme_parameters: tuple[float, int, int, int] | None = None,
) -> mm.System:
    """OpenMM System for a molecular package; force groups as in `TERMS` (and `DRUDE_TERMS`).

    Non-periodic packages use no cutoff. Periodic packages need `cutoff_nm`: Coulomb then
    uses PME (`ewald_tolerance`, or explicit `pme_parameters` = (α nm⁻¹, nx, ny, nz)), LJ is
    truncated or shifted at the cutoff. 1-4 pairs are computed without cutoff or shift.

    A polarizable package (spec 0.2.0, §5.4) gives `top.n_particles` particles in the extended
    order. The core of atom i carries q′ − q_DP, its Drude particle q_DP; Drude particles have no
    LJ and inherit their atom's exclusions; a core and its own Drude particle interact only through
    the spring. The dipole–dipole terms of every pair of polarizable atoms are screened by Thole
    within `thole_cutoff_nm` whatever its exclusion, at weight 1; the damped permanent–dipole terms
    keep w (both as in the spec text and the engine).
    """
    periodic = top.cell_nm is not None
    if periodic and cutoff_nm is None:
        raise ValueError("a periodic package needs a cutoff")
    dr = top.drude
    n0 = top.n_atoms
    system = mm.System()
    core_mass = top.masses_amu.astype(float).copy()
    if dr is not None:
        core_mass[dr.atom] -= dr.mass_amu  # the atom's mass_amu is the total mass M (§5.4)
    for mass in core_mass:
        system.addParticle(float(mass))
    if dr is not None:
        for mass in dr.mass_amu:
            system.addParticle(float(mass))
    if periodic:
        system.setDefaultPeriodicBoxVectors(*(mm.Vec3(*row) for row in top.cell_nm))
    for i, j, length in top.constraints:
        system.addConstraint(i, j, length)

    bonds = mm.HarmonicBondForce()
    for i, j, r0, k in top.bonds:
        bonds.addBond(i, j, r0, k)
    angles = mm.HarmonicAngleForce()
    for i, j, k, theta0, kk in top.angles:
        angles.addAngle(i, j, k, theta0, kk)
    dihedrals = mm.PeriodicTorsionForce()
    for i, j, k, m, n, phase, kk in top.periodic:
        dihedrals.addTorsion(i, j, k, m, n, phase, kk)
    rb = mm.RBTorsionForce()
    for i, j, k, m, c in top.rb:
        rb.addTorsion(i, j, k, m, *c)
    impropers = mm.PeriodicTorsionForce()
    for i, j, k, m, n, phase, kk in top.improper_periodic:
        impropers.addTorsion(i, j, k, m, n, phase, kk)
    # ½k(ξ − ξ0)² with ξ − ξ0 wrapped into one period around zero (spec §5.3).
    harmonic = mm.CustomTorsionForce(
        "0.5*k*d^2; d = theta - xi0 - 2*pi*floor((theta - xi0 + pi)/(2*pi)); pi = 3.141592653589793"
    )
    harmonic.addPerTorsionParameter("xi0")
    harmonic.addPerTorsionParameter("k")
    for i, j, k, m, xi0, kk in top.improper_harmonic:
        harmonic.addTorsion(i, j, k, m, [xi0, kk])

    # charge sites of each atom: (particle, charge) of the core and, if polarizable, of the Drude particle
    drude_of = {} if dr is None else {int(a): n0 + k for k, a in enumerate(dr.atom)}
    q_dp = {} if dr is None else {int(a): float(q) for a, q in zip(dr.atom, dr.charge_e, strict=True)}
    q_particle = [float(q) - q_dp.get(i, 0.0) for i, q in enumerate(top.charges_e)]
    if dr is not None:
        q_particle += [float(q) for q in dr.charge_e]

    def sites(i: int) -> list[int]:
        return [i, drude_of[i]] if i in drude_of else [i]

    # One exclusion set for every nonbonded force (OpenMM's CPU platform requires it): all particle pairs of the
    # excluded and 1-4 atom pairs, and every core with its own Drude particle.
    exclusions: list[tuple[int, int, float]] = []  # (x, y, w)
    for w, atom_pairs in ((0.0, top.excluded), (top.scale_14_coulomb, top.pairs14)):
        for i, j in atom_pairs:
            exclusions += [(x, y, w) for x in sites(i) for y in sites(j)]
    exclusions += [(core, d, 0.0) for core, d in drude_of.items()]
    coulomb = mm.NonbondedForce()
    for q in q_particle:
        coulomb.addParticle(q, 1.0, 0.0)
    for x, y, w in exclusions:
        coulomb.addException(x, y, w * q_particle[x] * q_particle[y], 1.0, 0.0)
    species = None
    if top.species_scale is not None:
        assert top.molecule_type_index is not None
        mtype = np.concatenate([top.molecule_type_index, np.zeros(top.n_particles - n0, dtype=int)])
        species = (mtype, top.species_scale)
    # Drude particles have no LJ (§5.4): ε = 0, and in a type table an extra type with ε = 0
    sig = np.concatenate([top.sigma_nm, np.ones(top.n_particles - n0)])
    eps = np.concatenate([top.epsilon_kjmol, np.zeros(top.n_particles - n0)])
    pairs = top.pairs
    if pairs is not None and dr is not None:
        nt = len(pairs.sigma_nm)
        sig_t, eps_t = np.ones((nt + 1, nt + 1)), np.zeros((nt + 1, nt + 1))
        sig_t[:nt, :nt], eps_t[:nt, :nt] = pairs.sigma_nm, pairs.epsilon_kjmol
        pairs = PairTable(np.concatenate([pairs.type_index, np.full(len(dr.atom), nt)]), sig_t, eps_t)
    lj = _lj_nonbonded(top.combination_rule, sig, eps, pairs, lj_mode == "potential-shift", species)
    for x, y, _ in exclusions:
        lj.addExclusion(x, y)
    lj.setUseLongRangeCorrection(False)
    if periodic:
        coulomb.setNonbondedMethod(mm.NonbondedForce.PME)
        coulomb.setCutoffDistance(cutoff_nm)
        coulomb.setEwaldErrorTolerance(ewald_tolerance)
        if pme_parameters is not None:
            coulomb.setPMEParameters(*pme_parameters)
        lj.setNonbondedMethod(mm.CustomNonbondedForce.CutoffPeriodic)
        lj.setCutoffDistance(cutoff_nm)
        lj.addGlobalParameter("rc", cutoff_nm)
    else:
        coulomb.setNonbondedMethod(mm.NonbondedForce.NoCutoff)
        lj.setNonbondedMethod(mm.CustomNonbondedForce.NoCutoff)
        if lj_mode != "truncate":
            raise ValueError("potential-shift needs a cutoff")
    lj14 = mm.CustomBondForce("4*eps*((sig/r)^12-(sig/r)^6)")
    lj14.addPerBondParameter("sig")
    lj14.addPerBondParameter("eps")
    for i, j in top.pairs14:
        sigma, epsilon = _mix(top, i, j)
        lj14.addBond(i, j, [sigma, top.scale_14_lj * epsilon])
    lj14.setUsesPeriodicBoundaryConditions(periodic)

    for group, force in (
        (1, bonds), (2, angles), (3, dihedrals), (3, rb), (4, impropers), (4, harmonic),
        (5, coulomb), (6, lj), (7, lj14),
    ):
        force.setForceGroup(group)
        system.addForce(force)
    if dr is not None:
        for group, force in _drude_forces(top, drude_of, periodic, [(x, y) for x, y, _ in exclusions]):
            force.setForceGroup(group)
            system.addForce(force)
    return system


def _tt_minus_one(order: int) -> str:
    """f_TT − 1 = −c exp(−b r) Σ_{n≤N} (b r)ⁿ/n! as an OpenMM expression in r, btt, ctt."""
    terms = ["1"] + [f"(btt*r)^{n}/{math.factorial(n)}" for n in range(1, order + 1)]
    return f"(-ctt*exp(-btt*r)*({' + '.join(terms)}))"


def _drude_forces(top: Topology, drude_of: dict[int, int], periodic: bool,
                  exclusions: list[tuple[int, int]]) -> list[tuple[int, mm.Force]]:  # fmt: skip
    """Spring (group 8), Thole (9) and Tang–Toennies (10) terms of §5.4.

    Pairs of polarizable atoms that are not excluded and not 1-4 go through CustomNonbondedForces over all
    particles (the non-polarizable ones carry a dipole charge of zero; the cutoff is `thole_cutoff_nm`, so the
    correction is zero beyond it, as g = w and f = 1 there). They share `exclusions` with the other nonbonded
    forces. The excluded and 1-4 pairs of polarizable atoms are explicit CustomBondForces with their own w.
    """
    dr = top.drude
    assert dr is not None
    rc = dr.thole_cutoff_nm
    alpha = dr.alpha_nm3
    pol = {int(a): k for k, a in enumerate(dr.atom)}  # atom -> row of dr
    out: list[tuple[int, mm.Force]] = []

    # ½ k |d|² from the coordinates, so that it is smooth at d = 0 (a Drude particle on its core); the
    # Drude particle is given in its core's image, so no minimum image is needed.
    spring = mm.CustomCompoundBondForce(2, "0.5*k*((x2-x1)^2 + (y2-y1)^2 + (z2-z1)^2)")
    spring.addPerBondParameter("k")
    for a, k in pol.items():
        spring.addBond([a, drude_of[a]], [float(dr.k_kjmol_nm2[k])])
    out.append((8, spring))

    # per particle: dipole charge δ (core −q_DP, Drude +q_DP), permanent q′ (core only), a, α^(1/6), damped
    particles = []
    for a, k in pol.items():
        q_dp = float(dr.charge_e[k])
        common = (float(dr.thole_a[k]), float(alpha[k]) ** (1.0 / 6.0), float(dr.damped[k]))
        particles.append((a, -q_dp, float(top.charges_e[a]), *common))
        particles.append((drude_of[a], q_dp, 0.0, *common))
    index = {p[0]: n for n, p in enumerate(particles)}
    special: dict[tuple[int, int], float] = {}
    for w, atom_pairs in ((0.0, top.excluded), (top.scale_14_coulomb, top.pairs14)):
        for i, j in atom_pairs:
            if i in pol and j in pol:
                special[(i, j)] = w

    def nonbonded(expression: str) -> mm.CustomNonbondedForce:
        f = mm.CustomNonbondedForce(expression)
        for name in ("dq", "qp", "ath", "pa", "damp"):
            f.addPerParticleParameter(name)
        f.addGlobalParameter("ke", COULOMB_KJMOL_NM)
        for n in range(top.n_particles):
            # a non-polarizable atom: no dipole charge, so every term with it is zero (a, α^(1/6) = 1 keep s finite)
            row = particles[index[n]][1:] if n in index else (0.0, 0.0, 1.0, 1.0, 0.0)
            f.addParticle(list(row))
        for x, y in exclusions:
            f.addExclusion(x, y)
        f.setNonbondedMethod(mm.CustomNonbondedForce.CutoffPeriodic if periodic else mm.CustomNonbondedForce.CutoffNonPeriodic)
        f.setCutoffDistance(rc)
        f.setUseLongRangeCorrection(False)
        return f

    thole_s = "s = 0.5*(ath1 + ath2)/(pa1*pa2)"
    # w = 1 here, so S − w = −(1 + s r/2) exp(−s r): no difference of nearly equal numbers
    thole = nonbonded(f"ke*dq1*dq2*(-(1 + 0.5*s*r)*exp(-s*r))/r; {thole_s}")
    thole_b = mm.CustomBondForce("step(rcth - r)*ke*qq*(1 - (1 + 0.5*s*r)*exp(-s*r) - w)/r")
    for name in ("qq", "s", "w"):
        thole_b.addPerBondParameter(name)
    thole_b.addGlobalParameter("ke", COULOMB_KJMOL_NM)
    thole_b.addGlobalParameter("rcth", rc)
    for (i, j), w in special.items():
        pi, pj = particles[index[i]], particles[index[j]]
        s = 0.5 * (pi[3] + pj[3]) / (pi[4] * pj[4])
        for x in (i, drude_of[i]):
            for y in (j, drude_of[j]):
                qq = particles[index[x]][1] * particles[index[y]][1]
                thole_b.addBond(x, y, [qq, s, w])
    thole_b.setUsesPeriodicBoundaryConditions(periodic)
    out += [(9, thole), (9, thole_b)]

    if dr.damping is not None and dr.damped.any():
        b, c, order = dr.damping
        fm1 = _tt_minus_one(order)
        tt = nonbonded(f"step(damp1 + damp2 - 0.5)*ke*(qp1*dq2 + dq1*qp2)*{fm1}/r")
        tt.addGlobalParameter("btt", b)
        tt.addGlobalParameter("ctt", c)
        tt_b = mm.CustomBondForce(f"step(rcth - r)*ke*w*qx*{fm1}/r")
        tt_b.addPerBondParameter("w")
        tt_b.addPerBondParameter("qx")
        for name, value in (("ke", COULOMB_KJMOL_NM), ("rcth", rc), ("btt", b), ("ctt", c)):
            tt_b.addGlobalParameter(name, value)
        for (i, j), w in special.items():
            if not (dr.damped[pol[i]] or dr.damped[pol[j]]):
                continue
            for x in (i, drude_of[i]):
                for y in (j, drude_of[j]):
                    px, py = particles[index[x]], particles[index[y]]
                    qx = px[2] * py[1] + px[1] * py[2]
                    if qx != 0.0:
                        tt_b.addBond(x, y, [w, qx])
        tt_b.setUsesPeriodicBoundaryConditions(periodic)
        out += [(10, tt), (10, tt_b)]
    return out


def lj_tail_energy(top: Topology, cutoff_nm: float, cell_nm: np.ndarray | None = None) -> float:
    """Analytic long-range LJ energy beyond rc of a molecular package (kJ/mol), in the box `cell_nm`
    (default: the package's).

    E = (8π/3V) Σ_a Σ_b N_a N_b ε_ab σ_ab³ [(σ_ab/rc)⁹/3 − (σ_ab/rc)³] over classes of atoms with equal
    LJ parameters and, with a species scale, equal molecule type; ε_ab includes pair overrides and
    K_LJ (spec 0.2.0, §5.5: the correction uses ε_ij,eff). Without a scale it equals
    `lj_dispersion_correction_types`. Drude particles have no LJ.
    """
    cell = top.cell_nm if cell_nm is None else np.asarray(cell_nm, dtype=float)
    if cell is None:
        raise NotImplementedError("periodic box only")
    if top.pairs is not None:
        lj_key = [int(t) for t in top.pairs.type_index]
    else:
        lj_key = list(zip(top.sigma_nm.tolist(), top.epsilon_kjmol.tolist(), strict=True))
    mtype = top.molecule_type_index if top.species_scale is not None else np.zeros(top.n_atoms, dtype=int)
    keys = list(zip(lj_key, mtype.tolist(), strict=True))
    rep: dict = {}  # one atom per class
    count: dict = {}
    for i, key in enumerate(keys):
        rep.setdefault(key, i)
        count[key] = count.get(key, 0) + 1
    classes = list(rep)
    counts = np.array([count[c] for c in classes], dtype=float)
    n = len(classes)
    per_pair = np.zeros((n, n))
    for a in range(n):
        for b in range(n):
            sig, eps = _mix(top, rep[classes[a]], rep[classes[b]])
            x = sig / cutoff_nm
            per_pair[a, b] = eps * sig**3 * (x**9 / 3.0 - x**3)
    volume = abs(float(np.linalg.det(cell)))
    return 8.0 / 3.0 * math.pi / volume * float(counts @ per_pair @ counts)


def _groups(system: mm.System) -> dict[int, str]:
    """`TERMS`, plus the `DRUDE_TERMS` the system has forces in."""
    used = {system.getForce(k).getForceGroup() for k in range(system.getNumForces())}
    return {**TERMS, **{g: n for g, n in DRUDE_TERMS.items() if g in used}}


def energy_terms(system: mm.System, positions_nm: np.ndarray, cell_nm: np.ndarray | None = None) -> dict[str, float]:
    """Energy per term (kJ/mol, keys as in `TERMS` and, for a polarizable package, `DRUDE_TERMS`) and
    `total`, on the Reference platform. A polarizable system needs all particles (`extended_positions`)."""
    context = mm.Context(system, mm.VerletIntegrator(0.001), mm.Platform.getPlatformByName("Reference"))
    if cell_nm is not None:
        context.setPeriodicBoxVectors(*(mm.Vec3(*row) for row in cell_nm))
    context.setPositions(positions_nm)
    return context_energy_terms(context, system)


def context_energy_terms(context: mm.Context, system: mm.System) -> dict[str, float]:
    """`energy_terms` of an existing context at its current positions."""
    out = {}
    for group, name in _groups(system).items():
        state = context.getState(getEnergy=True, groups={group})
        out[name] = float(state.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole))
    out["total"] = float(
        context.getState(getEnergy=True).getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
    )
    return out


def term_forces(system: mm.System, positions_nm: np.ndarray, cell_nm: np.ndarray | None = None) -> dict[str, np.ndarray]:
    """Forces (kJ mol⁻¹ nm⁻¹) per term of `TERMS`, on the Reference platform."""
    context = mm.Context(system, mm.VerletIntegrator(0.001), mm.Platform.getPlatformByName("Reference"))
    if cell_nm is not None:
        context.setPeriodicBoxVectors(*(mm.Vec3(*row) for row in cell_nm))
    context.setPositions(positions_nm)
    out = {}
    for group, name in _groups(system).items():
        state = context.getState(getForces=True, groups={group})
        out[name] = np.asarray(state.getForces(asNumpy=True).value_in_unit(unit.kilojoule_per_mole / unit.nanometer))
    return out
