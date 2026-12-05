"""A0.1 Li⁺ LJ sensitivity map and R4 Li⁺ pair fits against the QM gas-phase targets.

    ../oracle/.venv/bin/python li_pair_fit.py PACKAGE.ucsys [...] [--qm QM.json] [--out OUT.json]

A0.1 (docs/design/IM-A0-li-lj-and-charges.md): a grid over the Li⁺ Lennard-Jones (σ, ε),
including the package's Jensen–Jorgensen 2006 point and the Wang & Wu 2026 (Dang) point of
docs/research/opls-pol/lj.json. Per grid point, per solvent, per q_Li the gas-phase
Li⁺–solvent binding energy and Li–O distance are minimized exactly as li_binding.py does (the
same systems, the same starts, PF₆⁻ decoupled, no cutoff, Reference platform). Reported: the
(σ, ε) points where Li–O meets the QM distance ± 0.02 Å, and the EC − EMC binding difference
there against the QM value.

R4 (ADR 0024): two least-squares fits to the QM targets of tools/qm (MP2/aug-cc-pVTZ, binding
energies and Li–O distances, Li⁺ on the carbonyl O):
  (A) one Li⁺ (σ, ε) for all solvents;
  (B) one Li⁺–O(carbonyl) (σ, ε) pair per solvent, applied as a pair override (ADR 0015
      semantics: the pair value replaces the combination rule for that type pair only).
Weights: 1 kcal/mol of binding energy counts as 0.02 Å of Li–O distance. That choice is ours
("mine"), not from the literature. (B) has as many parameters as targets per solvent; it
interpolates, it does not transfer.

Validation only, like tools/oracle: nothing in the components imports it.
"""

from __future__ import annotations

import argparse
import dataclasses
import hashlib
import json
import math
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "oracle"))

from li_binding import (
    ANGSTROM_PER_NM,
    FAR_NM,
    KCAL_IN_KJ,
    _minimize,
    _package_info,
    _starts,
    build_system,
)
from oracle import PairTable, Topology, combine, load_topology

HERE = Path(__file__).resolve()
REPO = HERE.parents[2]
QM_RESULTS = HERE.parents[1] / "qm" / "results" / "li_binding_mp2_aug-cc-pvtz.json"
PAPER_LJ = REPO / "docs" / "research" / "opls-pol" / "lj.json"

# Fit weights, our choice ("mine"): 1 kcal/mol of binding energy counts as 0.02 Å of distance.
WEIGHT_E_KCALMOL = 1.0
WEIGHT_R_ANGSTROM = 0.02
BAND_TOL_ANGSTROM = 0.02  # A0.1: Li–O at the QM value ± this

SIGMA_GRID_NM = [round(0.13 + 0.01 * i, 2) for i in range(17)]  # 0.13 .. 0.29 nm
EPSILON_GRID_KJMOL = np.geomspace(0.002, 2.0, 13).tolist()
Q_VALUES = (1.0, 0.75)  # 1.0 is the gas-phase QM condition; 0.75 (ζ) for reference

# least_squares variables: (σ nm, log10(ε kJ/mol)). Fit A keeps the map range: 2 kJ/mol is
# ~3x the largest cited Li+ epsilon (Wang & Wu 0.69). Wider, the cost falls monotonically —
# the fit tries to buy the missing induction with LJ attraction; there is no interior minimum.
# Fit B leaves epsilon open: the pair term is precisely where route A puts what the fixed
# charges miss, and the size of the fitted epsilon is part of the result.
BOUNDS_A = ([0.10, math.log10(0.002)], [0.35, math.log10(2.0)])
BOUNDS_B = ([0.10, -3.0], [0.35, math.log10(100.0)])
FIT_X0S = [
    (0.15, math.log10(0.7)),
    (0.20, math.log10(0.1)),
    (0.25, math.log10(0.02)),
    (0.16, math.log10(40.0)),
    (0.13, math.log10(5.0)),
]


@dataclasses.dataclass
class QmTarget:
    e_kcalmol: float
    r_angstrom: float


@dataclasses.dataclass
class Case:
    """One Li⁺ + solvent system (PF₆⁻ decoupled), prepared for repeated LJ evaluation."""

    name: str
    top: Topology
    li: int
    pf6: list[int]
    solvent: list[int]
    starts_rel: list[np.ndarray]  # Li starts, solvent-centred coordinates
    starts_carbonyl_rel: list[np.ndarray]
    carbonyl: set[int]  # global indices of the carbonyl O atoms
    base_nm: np.ndarray  # solvent-centred positions, decoupled atoms moved away
    e_alone_kjmol: float  # E(solvent, minimized), Li⁺ and PF₆⁻ decoupled
    types: list[str]  # atom type names in canonical order (for naming overrides)


@dataclasses.dataclass
class Evaluation:
    e_kjmol: float  # lowest minimum over the starts
    r_nm: float  # Li to nearest solvent atom at that minimum
    nearest_is_carbonyl: bool
    e_carbonyl_kjmol: float | None  # lowest minimum bound at the carbonyl O
    r_carbonyl_nm: float | None


def make_case(
    name: str,
    top: Topology,
    *,
    li: int,
    solvent: list[int],
    starts_rel: list[np.ndarray],
    starts_carbonyl_rel: list[np.ndarray] | None = None,
    carbonyl: set[int],
    pf6: list[int] | tuple[int, ...] = (),
    types: list[str],
) -> Case:
    """Assemble a Case: centre on the solvent, move decoupled atoms away, minimize the solvent."""
    base = top.positions_nm - top.positions_nm[solvent].mean(axis=0)
    for i in pf6:
        base[i] = base[i] + np.array([0.0, 0.0, -FAR_NM])
    q = top.charges_e.copy()
    eps = top.epsilon_kjmol.copy()
    for i in (*pf6, li):
        q[i] = 0.0
        eps[i] = 0.0
    alone = build_system(dataclasses.replace(top, cell_nm=None, charges_e=q, epsilon_kjmol=eps))
    pos = base.copy()
    pos[li] = np.array([FAR_NM, 0.0, 0.0])
    e_alone, _ = _minimize(alone, pos)
    return Case(
        name=name,
        top=top,
        li=li,
        pf6=list(pf6),
        solvent=list(solvent),
        starts_rel=[np.asarray(s, dtype=float) for s in starts_rel],
        starts_carbonyl_rel=[np.asarray(s, dtype=float) for s in (starts_carbonyl_rel or starts_rel)],
        carbonyl=set(carbonyl),
        base_nm=base,
        e_alone_kjmol=e_alone,
        types=list(types),
    )


def _type_names(path: Path) -> list[str]:
    """Atom type names in canonical atom order (components → instances → template)."""
    doc = json.loads((Path(path) / "system.json").read_text(encoding="utf-8"))
    types = []
    for comp in doc["components"]:
        mt = doc["molecule_types"][comp["molecule_type"]]
        types += [a["type"] for a in mt["atoms"]] * comp["count"]
    return types


def prepare_case(path: Path) -> Case:
    """A Case from a build_packages.sh-style package (Li⁺, PF₆⁻, one solvent)."""
    path = Path(path)
    top = load_topology(path)
    info = _package_info(path)
    li = info["Li"][0][0]
    pf6 = info["PF6"][0]
    ((name, (solvent, mt)),) = [(k, v) for k, v in info.items() if k not in ("Li", "PF6")]
    starts, carbonyl = _starts(top, solvent, mt)
    centre = top.positions_nm[solvent].mean(axis=0)
    # The starts that point along the C=O bond: exactly 0.2 nm from a carbonyl O (li_binding._starts).
    starts_carbonyl = [
        s
        for s in starts
        if any(abs(float(np.linalg.norm(s - top.positions_nm[o])) - 0.2) < 1e-9 for o in carbonyl)
    ]
    return make_case(
        name,
        top,
        li=li,
        solvent=solvent,
        starts_rel=[np.asarray(s) - centre for s in starts],
        starts_carbonyl_rel=[np.asarray(s) - centre for s in starts_carbonyl],
        carbonyl=carbonyl,
        pf6=pf6,
        types=_type_names(path),
    )


def pair_table_override(
    case: Case, sigma_nm: np.ndarray, epsilon_kjmol: np.ndarray, pair: tuple[float, float]
) -> PairTable:
    """The ADR 0015 pair table: the combination rule everywhere (from the per-particle values
    as given, i.e. after any decoupling), except the Li⁺–O(carbonyl) type pair, which takes
    `pair` = (σ nm, ε kJ/mol)."""
    names = sorted(set(case.types))
    row = {t: k for k, t in enumerate(names)}
    atom_of: dict[int, int] = {}
    for i, t in enumerate(case.types):
        atom_of.setdefault(row[t], i)
    n = len(names)
    sig = np.zeros((n, n))
    eps = np.zeros((n, n))
    for a in range(n):
        ia = atom_of[a]
        for b in range(n):
            ib = atom_of[b]
            sig[a, b], eps[a, b] = combine(
                case.top.combination_rule,
                float(sigma_nm[ia]),
                float(epsilon_kjmol[ia]),
                float(sigma_nm[ib]),
                float(epsilon_kjmol[ib]),
            )
    li_row = row[case.types[case.li]]
    oc_row = row[case.types[min(case.carbonyl)]]
    sig[li_row, oc_row] = sig[oc_row, li_row] = pair[0]
    eps[li_row, oc_row] = eps[oc_row, li_row] = pair[1]
    return PairTable(np.array([row[t] for t in case.types]), sig, eps)


def evaluate(
    case: Case,
    *,
    q_li: float,
    lj_li: tuple[float, float] | None = None,
    pair_li_o: tuple[float, float] | None = None,
    starts: list[np.ndarray] | None = None,
) -> Evaluation:
    """E_bind and Li–O of the minimized complex. `lj_li` replaces the Li⁺ per-particle LJ
    (variant A / the map); `pair_li_o` overrides the Li⁺–O(carbonyl) pair only (variant B).
    At most one of the two. Energies relative to the case's minimized solvent."""
    if lj_li is not None and pair_li_o is not None:
        raise ValueError("either lj_li or pair_li_o, not both")
    top = case.top
    q = top.charges_e.copy()
    eps = top.epsilon_kjmol.copy()
    sig = top.sigma_nm.copy()
    for i in case.pf6:
        q[i] = 0.0
        eps[i] = 0.0
    q[case.li] = q_li
    pairs = None
    if pair_li_o is not None:
        pairs = pair_table_override(case, sig, eps, pair_li_o)
    elif lj_li is not None:
        sig[case.li], eps[case.li] = lj_li
    t = dataclasses.replace(top, cell_nm=None, charges_e=q, sigma_nm=sig, epsilon_kjmol=eps, pairs=pairs)
    system = build_system(t)
    best = best_c = None
    for s in starts if starts is not None else case.starts_rel:
        pos = case.base_nm.copy()
        pos[case.li] = s
        e, p = _minimize(system, pos)
        d = np.linalg.norm(p[case.solvent] - p[case.li], axis=1)
        near = case.solvent[int(d.argmin())]
        if best is None or e < best[0]:
            best = (e, float(d.min()), near)
        if near in case.carbonyl and (best_c is None or e < best_c[0]):
            best_c = (e, float(d.min()), near)
    assert best is not None
    e_c = r_c = None
    if best_c is not None:
        e_c, r_c = best_c[0] - case.e_alone_kjmol, best_c[1]
    return Evaluation(
        e_kjmol=best[0] - case.e_alone_kjmol,
        r_nm=best[1],
        nearest_is_carbonyl=best[2] in case.carbonyl,
        e_carbonyl_kjmol=e_c,
        r_carbonyl_nm=r_c,
    )


def load_targets(qm_file: Path) -> dict[str, QmTarget]:
    """QM targets per solvent from a tools/qm li_binding_qm.py results file."""
    rows = json.loads(Path(qm_file).read_text(encoding="utf-8"))
    out = {}
    for row in rows:
        solvent = Path(row["start"]).stem.split("_")[1]  # m0_EC_q1_li-carbonyl.xyz -> EC
        out[solvent] = QmTarget(float(row["e_bind_kcalmol"]), float(row["li_o_angstrom"]))
    return out


def literature_li_lj(case: Case) -> dict[str, dict[str, float]]:
    """The two cited Li⁺ LJ points: the package's (Jensen–Jorgensen 2006) and Wang & Wu 2026's."""
    paper = json.loads(PAPER_LJ.read_text(encoding="utf-8"))["types"]["Li"]
    return {
        "jensen_jorgensen_2006": {
            "sigma_nm": float(case.top.sigma_nm[case.li]),
            "epsilon_kjmol": float(case.top.epsilon_kjmol[case.li]),
            "source": "ucmd-builder library opls-aa-carbonates/Li.toml (Jensen & Jorgensen 2006)",
        },
        "wang_wu_2026_dang": {
            "sigma_nm": paper["sigma_A"] / ANGSTROM_PER_NM,
            "epsilon_kjmol": paper["epsilon_kcalmol"] * KCAL_IN_KJ,
            "source": "docs/research/opls-pol/lj.json (Wang & Wu 2026, SI Fig. 2, from Dang)",
        },
    }


def _residuals(
    params: np.ndarray,
    cases: list[Case],
    targets: dict[str, QmTarget],
    q_li: float,
    pair: bool,
) -> np.ndarray:
    """Weighted residuals: ΔE / WEIGHT_E_KCALMOL and Δr / WEIGHT_R_ANGSTROM (dimensionless).

    The carbonyl minimum is the target; if no start lands there, the overall minimum is used
    (it is then far off the target anyway). Fitting uses the carbonyl starts only.
    """
    lj = (float(params[0]), 10.0 ** float(params[1]))
    out = []
    for c in cases:
        ev = evaluate(
            c,
            q_li=q_li,
            starts=c.starts_carbonyl_rel,
            **({"pair_li_o": lj} if pair else {"lj_li": lj}),
        )
        e = ev.e_carbonyl_kjmol if ev.e_carbonyl_kjmol is not None else ev.e_kjmol
        r = ev.r_carbonyl_nm if ev.r_carbonyl_nm is not None else ev.r_nm
        t = targets[c.name]
        out.append((e / KCAL_IN_KJ - t.e_kcalmol) / WEIGHT_E_KCALMOL)
        out.append((r * ANGSTROM_PER_NM - t.r_angstrom) / WEIGHT_R_ANGSTROM)
    return np.array(out)


def fit_least_squares(
    cases: list[Case],
    targets: dict[str, QmTarget],
    *,
    q_li: float,
    pair: bool,
    x0s: list[tuple[float, float]] | None = None,
    bounds: tuple[list[float], list[float]] = BOUNDS_B,
) -> tuple[tuple[float, float], float, np.ndarray]:
    """Multi-start least squares; returns ((σ nm, ε kJ/mol), cost, weighted residuals)."""
    best = None
    for x0 in x0s or FIT_X0S:
        x0 = [min(max(x0[0], bounds[0][0]), bounds[1][0]),
              min(max(x0[1], bounds[0][1]), bounds[1][1])]
        sol = least_squares(
            _residuals, x0, bounds=bounds, args=(cases, targets, q_li, pair),
            xtol=1e-11, ftol=1e-11, gtol=1e-11,
        )
        if best is None or sol.cost < best.cost:
            best = sol
    assert best is not None
    return (float(best.x[0]), 10.0 ** float(best.x[1])), float(best.cost), best.fun


def run_map(cases: list[Case], q_li: float, points: list[tuple[float, float]]) -> dict:
    """The A0.1 grid: per solvent, [σ, ε, E_carbonyl, r_carbonyl, E_best, r_best, carbonyl?]."""
    out = {}
    for c in cases:
        rows = []
        for sigma_nm, eps_kjmol in points:
            ev = evaluate(c, q_li=q_li, lj_li=(sigma_nm, eps_kjmol))
            rows.append([
                round(sigma_nm, 4),
                round(eps_kjmol, 5),
                round(ev.e_carbonyl_kjmol / KCAL_IN_KJ, 3) if ev.e_carbonyl_kjmol is not None else None,
                round(ev.r_carbonyl_nm * ANGSTROM_PER_NM, 4) if ev.r_carbonyl_nm is not None else None,
                round(ev.e_kjmol / KCAL_IN_KJ, 3),
                round(ev.r_nm * ANGSTROM_PER_NM, 4),
                int(ev.nearest_is_carbonyl),
            ])
        out[c.name] = rows
    return out


def band_analysis(
    map_rows: dict[str, list], targets: dict[str, QmTarget], tol_angstrom: float
) -> dict:
    """Where Li–O meets QM ± tol, per solvent and in common; EC − EMC on the common points."""
    per_solvent = {}
    for name, rows in map_rows.items():
        good = [(r[0], r[1]) for r in rows if r[3] is not None
                and abs(r[3] - targets[name].r_angstrom) <= tol_angstrom]
        per_solvent[name] = {"n_in_band": len(good), "n_points": len(rows)}
    common = None
    for name, rows in map_rows.items():
        keys = {(r[0], r[1]) for r in rows if r[3] is not None
                and abs(r[3] - targets[name].r_angstrom) <= tol_angstrom}
        common = keys if common is None else common & keys
    common = common or set()
    points = []
    if "EC" in map_rows and "EMC" in map_rows:
        ec = {(r[0], r[1]): r for r in map_rows["EC"]}
        emc = {(r[0], r[1]): r for r in map_rows["EMC"]}
        for key in sorted(common):
            if key in ec and key in emc:
                points.append({
                    "sigma_nm": key[0],
                    "epsilon_kjmol": key[1],
                    "ec_minus_emc_kcalmol": round(ec[key][2] - emc[key][2], 3),
                    "li_o_ec_angstrom": ec[key][3],
                    "li_o_emc_angstrom": emc[key][3],
                })
    diff = [p["ec_minus_emc_kcalmol"] for p in points]
    union_diff = []
    if "EC" in map_rows and "EMC" in map_rows:
        ec = {(r[0], r[1]): r for r in map_rows["EC"]}
        emc = {(r[0], r[1]): r for r in map_rows["EMC"]}
        on_band = {
            k
            for k in ec
            if (ec[k][3] is not None
                and abs(ec[k][3] - targets["EC"].r_angstrom) <= tol_angstrom)
            or (k in emc and emc[k][3] is not None
                and abs(emc[k][3] - targets["EMC"].r_angstrom) <= tol_angstrom)
        }
        union_diff = [round(ec[k][2] - emc[k][2], 3) for k in sorted(on_band) if k in emc]
    return {
        "tolerance_angstrom": tol_angstrom,
        "per_solvent": per_solvent,
        "n_common_points": len(common),
        "common_points": points,
        "ec_minus_emc_range_kcalmol": [round(min(diff), 3), round(max(diff), 3)] if diff else None,
        "ec_minus_emc_on_any_band_point_kcalmol": (
            [round(min(union_diff), 3), round(max(union_diff), 3)] if union_diff else None
        ),
        "ec_minus_emc_qm_kcalmol": round(
            targets["EC"].e_kcalmol - targets["EMC"].e_kcalmol, 3
        ) if "EC" in targets and "EMC" in targets else None,
    }


def _report_fit(
    cases: list[Case],
    targets: dict[str, QmTarget],
    q_li: float,
    pair: bool,
    x0s=None,
    bounds: tuple[list[float], list[float]] = BOUNDS_B,
) -> dict:
    params, cost, _ = fit_least_squares(cases, targets, q_li=q_li, pair=pair, x0s=x0s,
                                        bounds=bounds)
    per_solvent = {}
    for c in cases:
        ev = evaluate(
            c, q_li=q_li, **({"pair_li_o": params} if pair else {"lj_li": params})
        )  # all starts for the report
        e = ev.e_carbonyl_kjmol if ev.e_carbonyl_kjmol is not None else ev.e_kjmol
        r = ev.r_carbonyl_nm if ev.r_carbonyl_nm is not None else ev.r_nm
        t = targets[c.name]
        per_solvent[c.name] = {
            "e_bind_kcalmol": round(e / KCAL_IN_KJ, 3),
            "e_bind_qm_kcalmol": t.e_kcalmol,
            "residual_e_kcalmol": round(e / KCAL_IN_KJ - t.e_kcalmol, 3),
            "li_o_angstrom": round(r * ANGSTROM_PER_NM, 4),
            "li_o_qm_angstrom": t.r_angstrom,
            "residual_r_angstrom": round(r * ANGSTROM_PER_NM - t.r_angstrom, 4),
            "nearest_is_carbonyl": ev.nearest_is_carbonyl,
        }
    out = {
        "sigma_nm": round(params[0], 5),
        "epsilon_kjmol": round(params[1], 5),
        "epsilon_kcalmol": round(params[1] / KCAL_IN_KJ, 5),
        "at_bounds": (
            any(abs(params[0] - b) < 1e-4 for b in (bounds[0][0], bounds[1][0]))
            or any(abs(math.log10(params[1]) - b) < 1e-4 for b in (bounds[0][1], bounds[1][1]))
        ),
        "epsilon_bounds_kjmol": [round(10.0 ** bounds[0][1], 5), round(10.0 ** bounds[1][1], 5)],
        "q_li_e": q_li,
        "weighted_cost": round(cost, 4),
        "per_solvent": per_solvent,
    }
    if "EC" in per_solvent and "EMC" in per_solvent:
        out["ec_minus_emc_kcalmol"] = round(
            per_solvent["EC"]["e_bind_kcalmol"] - per_solvent["EMC"]["e_bind_kcalmol"], 3
        )
        out["ec_minus_emc_qm_kcalmol"] = round(
            targets["EC"].e_kcalmol - targets["EMC"].e_kcalmol, 3
        )
    return out


def _sha256(path: Path) -> str:
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def _repo_rel(path: Path) -> str:
    """Repo-relative POSIX path for the provenance; the results JSON never holds absolute paths."""
    try:
        return Path(path).resolve().relative_to(REPO).as_posix()
    except ValueError:
        return Path(path).as_posix()


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("packages", nargs="+", type=Path)
    ap.add_argument("--qm", type=Path, default=QM_RESULTS)
    ap.add_argument("--out", type=Path, default=None, help="write the results JSON here")
    ap.add_argument("--map-only", action="store_true", help="skip the fits (the A0.1 map only)")
    args = ap.parse_args()

    cases = [prepare_case(p) for p in args.packages]
    targets = {c.name: load_targets(args.qm)[c.name] for c in cases}
    points = [(s, e) for s in SIGMA_GRID_NM for e in EPSILON_GRID_KJMOL]
    lit = literature_li_lj(cases[0])
    lit_points = [(v["sigma_nm"], v["epsilon_kjmol"]) for v in lit.values()]
    all_points = points + lit_points

    grid = {"sigma_nm": SIGMA_GRID_NM, "epsilon_kjmol": [round(e, 5) for e in EPSILON_GRID_KJMOL],
            "extra_points": {k: {"sigma_nm": round(v["sigma_nm"], 4),
                                 "epsilon_kjmol": round(v["epsilon_kjmol"], 5)}
                             for k, v in lit.items()}}
    maps = {}
    for q in Q_VALUES:
        maps[f"{q:g}"] = run_map(cases, q, all_points)

    result = {
        "tool": "tools/ffcheck/li_pair_fit.py (A0.1 map + R4 fits, ADR 0024)",
        "provenance": {
            "qm_file": _repo_rel(args.qm),
            "qm_sha256": _sha256(args.qm),
            "qm_level": "MP2/aug-cc-pVTZ, frozen core (tools/qm, Psi4 1.9.1)",
            "packages": {
                c.name: {
                    "path": _repo_rel(p),
                    "system_json_sha256": _sha256(Path(p) / "system.json"),
                    "positions_npy_sha256": _sha256(Path(p) / "positions.npy"),
                }
                for c, p in zip(cases, args.packages, strict=True)
            },
            "li_lj_references": lit,
        },
        "weights": {
            "energy_kcalmol": WEIGHT_E_KCALMOL,
            "distance_angstrom": WEIGHT_R_ANGSTROM,
            "note": "our choice (mine): 1 kcal/mol of binding energy counts as 0.02 Å of Li-O",
        },
        "targets": {
            k: {"e_bind_kcalmol": v.e_kcalmol, "li_o_angstrom": v.r_angstrom}
            for k, v in targets.items()
        },
        "grid": grid,
        "a01_map": {
            "columns": ["sigma_nm", "epsilon_kjmol", "e_carbonyl_kcalmol", "li_o_carbonyl_angstrom",
                        "e_best_kcalmol", "li_o_best_angstrom", "nearest_is_carbonyl"],
            "per_q_li": maps,
            "band": {q: band_analysis(m, targets, BAND_TOL_ANGSTROM) for q, m in maps.items()},
        },
    }
    if not args.map_only:
        fit_a = _report_fit(cases, targets, q_li=1.0, pair=False, bounds=BOUNDS_A)
        fit_a["note"] = (
            "epsilon bounded to the map range; the cost falls monotonically with epsilon, "
            "so this is a boundary-constrained compromise, not an interior minimum"
        )
        fit_b = {}
        for c in cases:
            one = _report_fit([c], targets, q_li=1.0, pair=True)
            oc = min(c.carbonyl)
            one["override_types"] = [c.types[c.li], c.types[oc]]
            one["note"] = "as many parameters as targets for one solvent: interpolation"
            fit_b[c.name] = one
        result["fit_a_global_li_lj"] = fit_a
        result["fit_b_pair_overrides"] = fit_b

    text = json.dumps(result, indent=1)
    if args.out:
        args.out.parent.mkdir(parents=True, exist_ok=True)
        args.out.write_text(text + "\n", encoding="utf-8")
        print(f"wrote {args.out}")
    else:
        print(text)


if __name__ == "__main__":
    main()
