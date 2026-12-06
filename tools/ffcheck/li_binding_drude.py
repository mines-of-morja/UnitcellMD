"""Gas-phase Li⁺–solvent binding with the transcribed OPLS&Pol Drude model (design: docs/design/M4-drude-diagnostic.md).

    ../oracle/.venv/bin/python li_binding_drude.py PACKAGE.ucsys [...] [--exclusion exclude|screened] [--no-tt]

A *diagnostic*, not a model: bonded and LJ terms come from our own package (LigParGen or Caleman
OPLS-AA), the charges q', polarizabilities and the Drude set-up from OPLS&Pol (Wang & Wu, npj
Comput. Mater. 12, 248 (2026), SI Tables 7-10, Eq. 9-24), read from docs/research/opls-pol/parameters.json.
Nothing enters a package, a study or main.

Implementation (all energies kJ/mol, lengths nm, charges e):
- Drude spring U = K_D r² (SI Eq. 9) as a harmonic bond with k = 2 K_D, K_D = 500 kcal mol⁻¹ Å⁻².
- q_D from α = k_e q_D² / k (the SI's Eq. 13 without the Coulomb constant, which LAMMPS' real units
  hide); tested against a finite-field response.
- All electrostatics are explicit pair terms (SI Eq. 19-24): plain Coulomb of q', Thole S(r) on the dipole parts
  of every Drude pair, Tang-Toennies f_TT on the q'-dipole cross terms of the Li⁺ pairs.
- Special-bond weights w come from the package (1-2, 1-3 → 0; 1-4 → scale_14_coulomb).
  `exclusion="exclude"`: w multiplies every term, as printed in Eq. 19-24. `"screened"`: the Thole dipole
  terms of excluded intramolecular pairs stay at weight 1 (the CHARMM-Drude reading of "regardless of
  connectivity"). The SI does not say which one LAMMPS applies; the spread is a stated systematic.
- LJ: `lj="paper"` (default) uses the paper's own table (SI Fig. 2, read from the image into
  docs/research/opls-pol/lj.json: Li⁺ σ = 1.506 Å, ε = 0.165 kcal/mol, OPLS-AA types for the rest) for Li⁺ and
  the solvent atoms; `lj="package"` keeps the package's. K_LJ = 1 for all Li⁺ pairs and for one molecule
  alone (the gas phase has no other pair). Bonded terms are always the package's.
"""

from __future__ import annotations

import argparse
import dataclasses
import json
import math
import sys
from pathlib import Path

import numpy as np
import openmm as mm
from openmm import unit

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "oracle"))
from li_binding import (
    COULOMB_KJMOL_NM,
    FAR_NM,
    KCAL_IN_KJ,
    _package_info,
    _starts,
)
from oracle import load_topology, molecular_system

PARAMETERS = Path(__file__).resolve().parents[2] / "docs/research/opls-pol/parameters.json"
LJ_TABLE = Path(__file__).resolve().parents[2] / "docs/research/opls-pol/lj.json"

NM_PER_ANGSTROM = 0.1  # exact (definition)
K_D_KJMOL_NM2 = 500.0 * KCAL_IN_KJ / NM_PER_ANGSTROM**2  # SI Eq. 9: 500 kcal/mol/Å²
THOLE_A = 2.6  # SI, all polarizable particles
TT_B_PER_NM = 4.5 / NM_PER_ANGSTROM  # SI Eq. 17: b_TT = 4.5 (Å⁻¹, as in CL&Pol)
TT_C = 1.0
DRUDE_MASS_AMU = 0.4  # SI, DP mass
DEBYE_E_NM = 0.020819434  # 1 D in e nm: (1e-21/c) C m / e = 0.0208194 e nm (CODATA c, e)

LJ_EXTRA_PARTICLE = (1.0, 0.0)  # sigma, epsilon of added Drude particles: no LJ


@dataclasses.dataclass
class Site:
    """One atom of the polarizable model. `drude` is the particle index of its DP or None (H)."""

    core: int  # particle index of the DC (or of the H atom)
    drude: int | None
    q: float  # q' (e), SI Eq. 11
    q_d: float  # |q_D| (e), 0 for H
    alpha_nm3: float | None  # lumped heavy-atom polarizability, None for H
    is_li: bool = False


def drude_charge(alpha_nm3: float, k_spring: float = 2.0 * K_D_KJMOL_NM2) -> float:
    """q_D (e) from α (nm³) and the spring constant k (kJ mol⁻¹ nm⁻²): α = k_e q_D² / k."""
    return math.sqrt(alpha_nm3 * k_spring / COULOMB_KJMOL_NM)


def thole_s(a: Site, b: Site, a_thole: float = THOLE_A) -> float:
    """s_ks (nm⁻¹) of SI Eq. 16: a_ks / (α_k α_s)^(1/6) with the mean a = a_thole."""
    assert a.alpha_nm3 and b.alpha_nm3
    return a_thole / (a.alpha_nm3 * b.alpha_nm3) ** (1.0 / 6.0)


def thole_damping(r: float, s: float) -> float:
    """S(r) = 1 − (1 + s r / 2) exp(−s r), SI Eq. 15."""
    return 1.0 - (1.0 + 0.5 * s * r) * math.exp(-s * r)


def tt_damping(r: float, b: float = TT_B_PER_NM, c: float = TT_C) -> float:
    """f_TT(r) = 1 − c exp(−b r) Σ_{N=0..4} (b r)^N / N!, SI Eq. 17."""
    x = b * r
    return 1.0 - c * math.exp(-x) * sum(x**n / math.factorial(n) for n in range(5))


# (i, j, c0, c1, c2, s): E = k_e/r · (c0 + c1 f_TT(r) + c2 S(r; s)), charges products in e².
PairTerm = tuple[int, int, float, float, float, float]


def pair_terms(a: Site, b: Site, w: float, w_dipole: float, *, tt: bool = True) -> list[PairTerm]:
    """Electrostatic pair terms between two atoms of the model, SI Eq. 19-24.

    `w` is the special-bond weight; `w_dipole` the weight of the Thole dipole terms (equal to `w`
    unless the "screened" reading is used). The own DC-DP pair of one atom is the spring only.
    """
    out: list[PairTerm] = []
    li_pair = tt and (a.is_li or b.is_li)

    def add(i: int, j: int, plain: float, cross_tt: float, dipole: float, s: float) -> None:
        out.append((i, j, w * plain, w * cross_tt, w_dipole * dipole, s))

    if a.drude is not None and b.drude is not None:
        s = thole_s(a, b)
        cross = a.q * b.q_d + a.q_d * b.q
        add(a.core, b.core, a.q * b.q + (0.0 if li_pair else cross), cross if li_pair else 0.0,
            a.q_d * b.q_d, s)
        add(a.drude, b.drude, 0.0, 0.0, a.q_d * b.q_d, s)
        for core_site, drude_site in ((a, b), (b, a)):  # DC of one with the DP of the other
            q_cross = -core_site.q * drude_site.q_d
            add(core_site.core, drude_site.drude, 0.0 if li_pair else q_cross,
                q_cross if li_pair else 0.0, -core_site.q_d * drude_site.q_d, s)
    elif a.drude is not None or b.drude is not None:
        p, h = (a, b) if a.drude is not None else (b, a)  # polarizable atom, H
        add(p.core, h.core, h.q * (p.q + p.q_d), 0.0, 0.0, 1.0)
        assert p.drude is not None
        add(p.drude, h.core, -h.q * p.q_d, 0.0, 0.0, 1.0)
    else:
        add(a.core, b.core, a.q * b.q, 0.0, 0.0, 1.0)
    return out


def pair_energy(terms: list[PairTerm], positions: np.ndarray, *, ke: float = COULOMB_KJMOL_NM) -> float:
    """Reference (pure Python) energy of `pair_terms`, for the tests."""
    e = 0.0
    for i, j, c0, c1, c2, s in terms:
        r = float(np.linalg.norm(positions[i] - positions[j]))
        e += ke / r * (c0 + c1 * tt_damping(r) + c2 * thole_damping(r, s))
    return e


def coulomb_force(terms: list[PairTerm]) -> mm.CustomBondForce:
    """The explicit pair list as one CustomBondForce (S and f_TT evaluated in the expression)."""
    f = mm.CustomBondForce(
        "ke/r*(c0 + c1*(1 - ctt*exp(-btt*r)*(1 + btt*r + (btt*r)^2/2 + (btt*r)^3/6 + (btt*r)^4/24))"
        " + c2*(1 - (1 + 0.5*s*r)*exp(-s*r)))"
    )
    f.addGlobalParameter("ke", COULOMB_KJMOL_NM)
    f.addGlobalParameter("btt", TT_B_PER_NM)
    f.addGlobalParameter("ctt", TT_C)
    for name in ("c0", "c1", "c2", "s"):
        f.addPerBondParameter(name)
    for i, j, c0, c1, c2, s in terms:
        f.addBond(i, j, [c0, c1, c2, s])
    return f


# --- the labels of the transcribed tables on our package atoms ---------------------------------


def label_atoms(solvent: str, elements: list[str], bonds: list[tuple[int, int]]) -> list[str]:
    """Table 7 label of every template atom, from element and bonding (not from names or order).

    EMC, as drawn in SI Fig. 1 (SI page 15): C44H₃–C42H₂–O42–C41(=O41)–O43–C43H₃, i.e. the CH₂
    side is O42/C42/H41, the O-CH₃ side O43/C43/H43, the ethyl CH₃ C44/H42. Table 7 alone does not
    say which is which; before the figure was read (second reading, 2026-12-06,
    docs/research/opls-pol/second-reading.md) the H labels of the two methyls were inferred the
    other way round.
    """
    n = len(elements)
    nb: list[list[int]] = [[] for _ in range(n)]
    for i, j in bonds:
        nb[i].append(j)
        nb[j].append(i)
    n_h = [sum(elements[k] == "H" for k in nb[i]) for i in range(n)]
    labels = [""] * n
    for i, el in enumerate(elements):
        heavy_nb = [k for k in nb[i] if elements[k] != "H"]
        if el == "C" and sum(elements[k] == "O" for k in nb[i]) == 3:
            labels[i] = {"EC": "C22", "EMC": "C41", "DMC": "C52"}[solvent]
        elif el == "O" and len(nb[i]) == 1:
            labels[i] = {"EC": "O22", "EMC": "O41", "DMC": "O52"}[solvent]
        elif el == "O":
            other = next(k for k in heavy_nb if not (elements[k] == "C" and n_h[k] == 0))
            if solvent == "EC":
                labels[i] = "O21"
            elif solvent == "DMC":
                labels[i] = "O51"
            else:
                labels[i] = "O42" if n_h[other] == 2 else "O43"
        elif el == "C":
            if solvent == "EC":
                labels[i] = "C21"
            elif solvent == "DMC":
                labels[i] = "C51"
            elif n_h[i] == 2:
                labels[i] = "C42"
            else:
                bonded_o = any(elements[k] == "O" for k in nb[i])
                labels[i] = "C43" if bonded_o else "C44"
        elif el != "H":
            raise ValueError(f"{solvent}: unexpected element {el}")
    for i, el in enumerate(elements):
        if el == "H":
            parent = labels[nb[i][0]]
            labels[i] = {"C21": "H21", "C51": "H51", "C42": "H41", "C43": "H43", "C44": "H42"}[parent]
    return labels


def species_sites(
    solvent: str, labels: list[str], elements: list[str], bonds: list[tuple[int, int]], params: dict
) -> list[tuple[float, float | None]]:
    """(q', α in nm³ lumped over bonded H, or None for H) for every template atom."""
    table = {a["label"]: a for a in params["molecules"][solvent]["atoms"]}
    out: list[tuple[float, float | None]] = []
    for i, lab in enumerate(labels):
        q = table[lab]["q"]
        if elements[i] == "H":
            out.append((q, None))
            continue
        lumped = table[lab]["alpha"]
        for a, b in bonds:
            for me, other in ((a, b), (b, a)):
                if me == i and elements[other] == "H":
                    lumped += table[labels[other]]["alpha"]
        out.append((q, lumped * NM_PER_ANGSTROM**3))
    return out


def paper_lj(labels: list[str], solvent: str) -> list[tuple[float, float]]:
    """(σ nm, ε kJ/mol) of every template atom from the paper's LJ table (geometric mixing in the package)."""
    table = json.loads(LJ_TABLE.read_text(encoding="utf-8"))
    out = []
    for lab in labels:
        t = table["types"][table["sites"][solvent][lab]]
        out.append((t["sigma_A"] * NM_PER_ANGSTROM, t["epsilon_kcalmol"] * KCAL_IN_KJ))
    return out


def paper_lj_li() -> tuple[float, float]:
    t = json.loads(LJ_TABLE.read_text(encoding="utf-8"))["types"]["Li"]
    return t["sigma_A"] * NM_PER_ANGSTROM, t["epsilon_kcalmol"] * KCAL_IN_KJ


@dataclasses.dataclass
class DrudeSystem:
    system: mm.System
    n_particles: int
    sites: dict[int, Site]  # package atom index -> Site
    charges_e: np.ndarray  # per particle, for dipoles and an external field
    drude_of: dict[int, int]


def build(
    top,
    *,
    solvent_atoms: list[int],
    li: int | None,
    solvent_name: str,
    sites_params: list[tuple[float, float | None]],
    li_params: tuple[float, float | None],
    decouple: list[int],
    exclusion: str = "exclude",
    tt: bool = True,
    lj_override: dict[int, tuple[float, float]] | None = None,
) -> DrudeSystem:
    """System with bonded and LJ terms of the package, Drude particles, and explicit electrostatics."""
    n0 = top.n_atoms
    eps = top.epsilon_kjmol.copy()
    sig = top.sigma_nm.copy()
    for i, (sg, ep) in (lj_override or {}).items():
        sig[i], eps[i] = sg, ep
    for i in decouple:
        eps[i] = 0.0
    t = dataclasses.replace(
        top, cell_nm=None, charges_e=np.zeros(n0), sigma_nm=sig, epsilon_kjmol=eps
    )
    system = molecular_system(t)
    sites: dict[int, Site] = {}
    drude_of: dict[int, int] = {}
    charges = list(np.zeros(n0))
    bonds_spring = mm.HarmonicBondForce()
    k_spring = 2.0 * K_D_KJMOL_NM2  # U = K_D r² = ½ (2 K_D) r²

    def add_drude(core: int, q_prime: float, alpha: float, is_li: bool = False) -> None:
        q_d = drude_charge(alpha, k_spring)
        idx = system.getNumParticles()
        system.addParticle(DRUDE_MASS_AMU)
        for f in system.getForces():
            if isinstance(f, mm.NonbondedForce):
                f.addParticle(0.0, 1.0, 0.0)
            elif isinstance(f, mm.CustomNonbondedForce):
                f.addParticle(list(LJ_EXTRA_PARTICLE))
        bonds_spring.addBond(core, idx, 0.0, k_spring)
        drude_of[core] = idx
        sites[core] = Site(core, idx, q_prime, q_d, alpha, is_li)
        charges[core] = q_prime + q_d
        charges.append(-q_d)

    for atom, (q, alpha) in zip(solvent_atoms, sites_params, strict=True):
        if alpha is None:
            sites[atom] = Site(atom, None, q, 0.0, None)
            charges[atom] = q
        else:
            add_drude(atom, q, alpha)
    if li is not None:
        if li_params[1] is None:  # fixed charge: Li⁺ is a plain point charge
            sites[li] = Site(li, None, li_params[0], 0.0, None, is_li=True)
            charges[li] = li_params[0]
        else:
            add_drude(li, li_params[0], li_params[1], is_li=True)
    system.addForce(bonds_spring)

    weight: dict[tuple[int, int], float] = {}
    for i, j in top.excluded:
        weight[(min(i, j), max(i, j))] = 0.0
    for i, j in top.pairs14:
        weight[(min(i, j), max(i, j))] = top.scale_14_coulomb
    terms: list[PairTerm] = []
    active = sorted(sites)
    for x, i in enumerate(active):
        for j in active[x + 1:]:
            w = weight.get((i, j), 1.0)
            w_dip = 1.0 if (exclusion == "screened" and (i, j) in weight) else w
            terms += pair_terms(sites[i], sites[j], w, w_dip, tt=tt)
    terms = [t_ for t_ in terms if t_[2] != 0.0 or t_[3] != 0.0 or t_[4] != 0.0]
    system.addForce(coulomb_force(terms))
    return DrudeSystem(system, system.getNumParticles(), sites, np.array(charges), drude_of)


# --- minimization ----------------------------------------------------------------------------

TOLERANCE = 1e-6  # kJ/mol/nm


def initial_positions(ds: DrudeSystem, atom_positions_nm: np.ndarray) -> np.ndarray:
    """Atoms at `atom_positions_nm` (package order), each DP 0.001 nm along a fixed direction from its DC."""
    pos = np.zeros((ds.n_particles, 3))
    n0 = len(atom_positions_nm)
    pos[:n0] = atom_positions_nm
    direction = np.array([1.0, 1.0, 1.0]) / math.sqrt(3.0)
    for core, d in ds.drude_of.items():
        pos[d] = pos[core] + 0.001 * direction
    return pos


def minimize(system: mm.System, pos: np.ndarray, field=None) -> tuple[float, np.ndarray]:
    ctx = mm.Context(system, mm.VerletIntegrator(0.001), mm.Platform.getPlatformByName("Reference"))
    ctx.setPositions(pos)
    mm.LocalEnergyMinimizer.minimize(ctx, TOLERANCE, 0)
    st = ctx.getState(getEnergy=True, getPositions=True)
    return (
        st.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole),
        np.array(st.getPositions(asNumpy=True).value_in_unit(unit.nanometer)),
    )


def dipole_debye(ds: DrudeSystem, pos: np.ndarray, centre: np.ndarray) -> float:
    mu = (ds.charges_e[:, None] * (pos - centre)).sum(axis=0)
    return float(np.linalg.norm(mu) / DEBYE_E_NM)


def load_parameters() -> dict:
    return json.loads(PARAMETERS.read_text(encoding="utf-8"))


def run(
    path: Path,
    exclusion: str,
    tt: bool,
    lj: str = "paper",
    charges: str = "paper",
    drude: bool = True,
    q_li: float | None = None,
    li_lj: tuple[float, float] | None = None,
) -> dict:
    """One gas-phase binding calculation; see the module docstring.

    `li_lj` = (σ nm, ε kJ/mol) replaces the paper's Li⁺ LJ when `lj="li"` (the A0.1 map).
    """
    if li_lj is not None and lj != "li":
        raise ValueError("li_lj needs lj='li'")
    params = load_parameters()
    top = load_topology(path)
    info = _package_info(path)
    li = info["Li"][0][0]
    pf6 = info["PF6"][0]
    ((name, (solvent, mt)),) = [(k, v) for k, v in info.items() if k not in ("Li", "PF6")]
    elements = [a["element"] for a in mt["atoms"]]
    bonds = [tuple(b["atoms"]) for b in mt["bonds"]]
    labels = label_atoms(name, elements, bonds)
    sp = species_sites(name, labels, elements, bonds, params)
    if charges == "package":  # our own q (LigParGen / Caleman) instead of the RESP q' of Table 7
        sp = [(float(top.charges_e[a]), alpha) for a, (_, alpha) in zip(solvent, sp, strict=True)]
    if not drude:
        sp = [(q, None) for q, _ in sp]
    li_q = params["ions"]["Li+"]["atoms"][0]["q"] if q_li is None else q_li
    li_par = (li_q, params["ions"]["Li+"]["A"] * NM_PER_ANGSTROM**3 if drude else None)
    starts, carbonyl = _starts(top, solvent, mt)
    centre = top.positions_nm[solvent].mean(axis=0)
    base = top.positions_nm - centre
    for i in pf6:
        base[i] = base[i] + np.array([0.0, 0.0, -FAR_NM])
    override = None
    if lj == "paper":
        override = dict(zip(solvent, paper_lj(labels, name), strict=True))
        override[li] = paper_lj_li()
    elif lj == "li":  # the paper's Li⁺ only; the solvent keeps the package's LJ
        override = {li: paper_lj_li() if li_lj is None else li_lj}
    common = {
        "solvent_atoms": solvent, "solvent_name": name, "sites_params": sp, "li_params": li_par,
        "decouple": pf6, "exclusion": exclusion, "tt": tt, "lj_override": override,
    }
    # the solvent alone: Li⁺ with no LJ and no Drude (nothing acts on it)
    alone = build(top, li=None, **{**common, "decouple": [*pf6, li]})
    p_alone = base.copy()
    p_alone[li] = np.array([FAR_NM, 0.0, 0.0])
    e_alone, pos_alone = minimize(alone.system, initial_positions(alone, p_alone))
    mu = dipole_debye(alone, pos_alone, pos_alone[solvent].mean(axis=0))
    cplx = build(top, li=li, **common)
    best = best_c = None
    for s in starts:
        p = base.copy()
        p[li] = np.asarray(s) - centre
        e, pos = minimize(cplx.system, initial_positions(cplx, p))
        d = np.linalg.norm(pos[solvent] - pos[li], axis=1)
        near = solvent[int(d.argmin())]
        rec = {"e": e - e_alone, "d": float(d.min()), "near": near}
        if best is None or rec["e"] < best["e"]:
            best = rec
        if near in carbonyl and (best_c is None or rec["e"] < best_c["e"]):
            best_c = rec
    assert best is not None
    row = {
        "package": str(path),
        "solvent": name,
        "exclusion": exclusion,
        "tang_toennies": tt,
        "lj": lj,
        "q_li_e": li_q,
        "charges": charges,
        "drude": drude,
        "e_bind_kcalmol": round(best["e"] / KCAL_IN_KJ, 3),
        "li_o_nm": round(best["d"], 4),
        "nearest_is_carbonyl_o": best["near"] in carbonyl,
        "solvent_dipole_debye": round(mu, 3),
        "table_dipole_debye": params["molecules"][name]["mu_debye"],
    }
    if best_c is not None:
        row["e_bind_carbonyl_kcalmol"] = round(best_c["e"] / KCAL_IN_KJ, 3)
        row["li_o_carbonyl_nm"] = round(best_c["d"], 4)
    return row


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("packages", nargs="+", type=Path)
    ap.add_argument("--exclusion", choices=("exclude", "screened"), default="exclude")
    ap.add_argument("--no-tt", action="store_true", help="switch the Li⁺ Tang-Toennies damping off")
    ap.add_argument("--lj", choices=("paper", "li", "package"), default="paper",
                    help="paper: all LJ of the paper's table; li: only Li⁺; package: our own")
    ap.add_argument("--q-li", type=float, default=None, help="Li⁺ charge (default 1)")
    ap.add_argument("--charges", choices=("paper", "package"), default="paper")
    ap.add_argument("--no-drude", action="store_true", help="fixed charges only (the paper's CFF comparison)")
    args = ap.parse_args()
    rows = [
        run(p, args.exclusion, not args.no_tt, args.lj, args.charges, not args.no_drude, args.q_li)
        for p in args.packages
    ]
    json.dump(rows, sys.stdout, indent=1)
    print()


if __name__ == "__main__":
    main()
