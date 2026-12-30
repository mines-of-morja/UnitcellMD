"""Torsion fit to relaxed QM scans for R1-t and the diagnostic M1-t.

Design: docs/design/R1-t-torsions.md §3 and §4. Defaults: tools/ffcheck/torsion_fit.toml (proposed,
pending the author). Runs with the oracle's venv (OpenMM, Reference platform):

    tools/oracle/.venv/bin/python tools/ffcheck/torsion_fit.py fit --target EMC=PKG.ucsys \
        --scans tools/qm/results/torsion_scan_EMC-*.json --out RUNDIR/fit_EMC_M1.json
    tools/oracle/.venv/bin/python tools/ffcheck/torsion_fit.py apply --fit RUNDIR/fit_EMC_M1.json \
        --package PKG.ucsys --out RUNDIR/EMC_M1t.ucsys

`fit`: the target is a one-molecule package of the model the torsions are fitted for (M1 now). E_rest
is that model's full energy with the refitted terms removed: every dihedral term whose central bond
is the central bond of a refitted quadruple and whose end atoms are both heavy (LigParGen's two terms
per C-O bond and EMC's chi). Bonds, angles, impropers, the kept torsions, 1-4 pairs with the model's
own scales and charges, and 1-5+ pairs stay. Per parameter set, opls-fourier V1..V3 (spec §5.3) are
fitted by weighted linear least squares to E_QM - E_rest, with one offset per scan. With
`geometry = "mm-relaxed"`, E_rest is taken at MM geometries: each QM point is relaxed in
rest + current fitted terms with harmonic restraints on the refitted dihedrals at their QM values;
relaxation and fit alternate until no V_n changes by more than the tolerance.

`apply`: the target package (any package holding the molecule type, e.g. a liquid) with the removed
terms replaced by the fitted ones, and a record in provenance.transforms (design §4). The output is
run data: never commit it, never copy it into a template.

The model enters only through `RestModel`. `FixedChargeRest` uses tools/oracle. Drude packages (R1)
need a Drude gas-phase evaluator (branch claude/fix-cohesion-step0): one more RestModel class.

Validation and parameter input only (ADR 0027 a)); no component imports this code.
"""

from __future__ import annotations

import argparse
import dataclasses
import datetime
import hashlib
import json
import math
import shutil
import subprocess
import sys
import tomllib
from collections.abc import Sequence
from dataclasses import dataclass
from pathlib import Path
from typing import Protocol

import numpy as np
import openmm as mm
from openmm import unit

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "tools/oracle"))
sys.path.insert(0, str(ROOT / "tools/qm"))
import oracle
from pol_r1_common import KJMOL_PER_HARTREE

CONFIG = HERE / "torsion_fit.toml"
REST_GROUPS = frozenset(oracle.TERMS)  # force groups 1..7 of oracle.molecular_system
RESTRAINT_GROUP, FITTED_GROUP = 10, 11
DRUDE_HOOK = (
    "the target has Drude particles (R1). The fit needs a RestModel whose energy() and relax() relax "
    "the Drude positions (SCF) at every geometry, with spec §5.4's all-drude-pairs screening. That "
    "gas-phase evaluator is being built on branch claude/fix-cohesion-step0; tools/oracle has no "
    "DrudeForce. Add a RestModel class for it here (design docs/design/R1-t-torsions.md §3)."
)
Quad = tuple[int, int, int, int]


# --- config --------------------------------------------------------------------------------------
@dataclass(frozen=True)
class FitConfig:
    status: str
    form: str
    orders: tuple[int, ...]
    energy: str
    geometry: str
    restrain: str
    restraint_k_kjmol_rad2: float
    convergence_kjmol: float
    max_iterations: int
    minimizer_tolerance: float
    full_below_kjmol: float
    weight_above: float
    bands: dict
    molecules: dict

    def record(self) -> dict:
        return {k: v for k, v in dataclasses.asdict(self).items() if k != "molecules"}


def load_config(path: Path = CONFIG, **override) -> FitConfig:
    raw = tomllib.loads(path.read_text(encoding="utf-8"))
    if raw["form"] != "opls-fourier" or not set(raw["orders"]) <= {1, 2, 3, 4}:
        raise ValueError("only opls-fourier with orders from 1..4 (spec §5.3)")
    cfg = FitConfig(
        raw["status"], raw["form"], tuple(raw["orders"]), raw["energy"], raw["geometry"], raw["restrain"],
        float(raw["restraint_k_kjmol_rad2"]), float(raw["convergence_kjmol"]), int(raw["max_iterations"]),
        float(raw["minimizer_tolerance"]), float(raw["weights"]["full_below_kjmol"]),
        float(raw["weights"]["weight_above"]), raw["bands"], raw["molecule"],
    )  # fmt: skip
    cfg = dataclasses.replace(cfg, **override)
    if cfg.energy not in ("energy", "geom") or cfg.geometry not in ("mm-relaxed", "qm"):
        raise ValueError(f"energy {cfg.energy!r} / geometry {cfg.geometry!r} unknown")
    if cfg.restrain not in ("refitted", "all-heavy"):
        raise ValueError(f"restrain {cfg.restrain!r} unknown")
    return cfg


# --- geometry and the opls-fourier basis -----------------------------------------------------------
def dihedral_rad(xyz: np.ndarray, q: Quad) -> float:
    """Dihedral angle i-j-k-l in radians (IUPAC sign, as OpenMM's torsion θ)."""
    p = np.asarray(xyz, float)
    i, j, k, m = q
    b0, b1, b2 = p[i] - p[j], p[k] - p[j], p[m] - p[k]
    b1 = b1 / np.linalg.norm(b1)
    v, w = b0 - (b0 @ b1) * b1, b2 - (b2 @ b1) * b1
    return float(math.atan2(np.cross(b1, v) @ w, v @ w))


def wrap_deg(d: float) -> float:
    return (d + 180.0) % 360.0 - 180.0


def fourier_basis(phi_rad, orders: Sequence[int]) -> np.ndarray:
    """opls-fourier basis (spec §5.3): ½(1 + cos φ), ½(1 − cos 2φ), ½(1 + cos 3φ), ½(1 − cos 4φ)."""
    phi = np.asarray(phi_rad, float)[..., None]
    n = np.asarray(orders)
    sign = np.where(n % 2 == 1, 1.0, -1.0)
    return 0.5 * (1.0 + sign * np.cos(n * phi))


def v_params(v: Sequence[float], orders: Sequence[int]) -> dict[str, float]:
    """spec §5.3 params of one opls-fourier term; orders not fitted are 0."""
    out = {f"v{n}_kjmol": 0.0 for n in (1, 2, 3, 4)}
    for n, x in zip(orders, v, strict=True):
        out[f"v{n}_kjmol"] = float(x)
    return out


# --- target --------------------------------------------------------------------------------------
@dataclass(frozen=True)
class Target:
    """A one-molecule package of the target model."""

    molecule: str
    names: list[str]
    elements: list[str]
    bonds: list[tuple[int, int]]
    doc: dict
    sha256: str
    path: Path


def load_target(package: Path) -> Target:
    raw = (package / "system.json").read_bytes()
    doc = json.loads(raw)
    comps = doc["components"]
    if len(comps) != 1 or comps[0]["count"] != 1:
        raise ValueError(f"{package}: a fit target is a one-molecule package, got {comps}")
    mol = comps[0]["molecule_type"]
    mt = doc["molecule_types"][mol]
    return Target(mol, [a["name"] for a in mt["atoms"]], [a["element"] for a in mt["atoms"]],
                  [tuple(b["atoms"]) for b in mt["bonds"]], doc, hashlib.sha256(raw).hexdigest(), package)  # fmt: skip


def resolve(names: Sequence[str], atoms: Sequence[str]) -> Quad:
    missing = [a for a in atoms if a not in names]
    if missing or len(atoms) != 4:
        raise ValueError(f"dihedral {list(atoms)}: unknown atoms {missing}")
    return tuple(names.index(a) for a in atoms)  # type: ignore[return-value]


def is_refitted(atoms: Sequence[int], quads: Sequence[Quad], elements: Sequence[str]) -> bool:
    """The removal rule: central bond of a refitted quadruple, both end atoms heavy."""
    bonds = {frozenset(q[1:3]) for q in quads}
    i, j, k, m = atoms[:4]
    return frozenset((j, k)) in bonds and elements[i] != "H" and elements[m] != "H"


def removed_terms(mtype: dict, quads: Sequence[Quad]) -> list[dict]:
    """The molecule type's dihedral terms the fit replaces, with atom names, form and params."""
    names = [a["name"] for a in mtype["atoms"]]
    el = [a["element"] for a in mtype["atoms"]]
    return [{"atoms": [names[i] for i in d["atoms"]], "form": d["form"], "params": d["params"]}
            for d in mtype.get("dihedrals", []) if is_refitted(d["atoms"], quads, el)]  # fmt: skip


def heavy_torsions(elements: Sequence[str], bonds) -> list[Quad]:
    """Every proper dihedral with four heavy atoms, one per (i, j, k, l) with j < k."""
    nb: list[set[int]] = [set() for _ in elements]
    for a, b in bonds:
        nb[a].add(b)
        nb[b].add(a)
    heavy = {i for i, e in enumerate(elements) if e != "H"}
    return [(i, j, k, m) for j in sorted(heavy) for k in sorted(nb[j] & heavy) if k > j
            for i in sorted((nb[j] & heavy) - {k}) for m in sorted((nb[k] & heavy) - {j}) if i != m]  # fmt: skip


def rotatable_heavy_bonds(elements, bonds) -> set[frozenset[int]]:
    """Bonds whose two atoms each have another heavy neighbour (their rotation moves heavy atoms)."""
    return {frozenset(t[1:3]) for t in heavy_torsions(elements, bonds)}


# --- the model -----------------------------------------------------------------------------------
class RestModel(Protocol):
    """E_rest of one molecule in vacuum and its restrained relaxation (positions in nm, kJ/mol)."""

    def energy(self, xyz_nm: np.ndarray) -> float: ...

    def relax(self, xyz_nm: np.ndarray, restraints: Sequence[tuple[Quad, float]],
              torsions: Sequence[tuple[Quad, dict[int, float]]], k_kjmol_rad2: float,
              tolerance: float) -> np.ndarray: ...  # fmt: skip

    def describe(self) -> dict: ...


class FixedChargeRest:
    """E_rest of a fixed-charge package through tools/oracle (OpenMM Reference, no cutoff)."""

    def __init__(self, target: Target, quads: Sequence[Quad]) -> None:
        if "drude" in target.doc.get("forcefield", {}):
            raise NotImplementedError(DRUDE_HOOK)
        top = dataclasses.replace(oracle.load_topology(target.path), cell_nm=None)

        def keep(t) -> bool:
            return not is_refitted(t[:4], quads, target.elements)

        self.top = dataclasses.replace(top, rb=[t for t in top.rb if keep(t)],
                                       periodic=[t for t in top.periodic if keep(t)])  # fmt: skip
        self.target = target
        self._ctx = self._context(oracle.molecular_system(self.top))

    @staticmethod
    def _context(system: mm.System) -> mm.Context:
        return mm.Context(
            system, mm.VerletIntegrator(0.001), mm.Platform.getPlatformByName("Reference")
        )

    def energy(self, xyz_nm) -> float:
        self._ctx.setPositions(np.asarray(xyz_nm))
        st = self._ctx.getState(getEnergy=True, groups=set(REST_GROUPS))
        return float(st.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole))

    def relax(self, xyz_nm, restraints, torsions, k_kjmol_rad2, tolerance) -> np.ndarray:
        system = oracle.molecular_system(self.top)
        res = mm.CustomTorsionForce(
            "0.5*k_r*d^2; d = theta - theta0 - 2*pi*floor((theta - theta0 + pi)/(2*pi)); pi = 3.141592653589793"
        )
        res.addGlobalParameter("k_r", k_kjmol_rad2)
        res.addPerTorsionParameter("theta0")
        for q, phi in restraints:
            res.addTorsion(*q, [phi])
        res.setForceGroup(RESTRAINT_GROUP)
        system.addForce(res)
        tors = mm.PeriodicTorsionForce()
        for q, v in torsions:
            for n, vn in v.items():  # ½ V_n (1 ± cos nφ) = (V_n/2)[1 + cos(nφ − φ0)], φ0 = 0 or π
                tors.addTorsion(*q, n, 0.0 if n % 2 else math.pi, 0.5 * vn)
        tors.setForceGroup(FITTED_GROUP)
        system.addForce(tors)
        ctx = self._context(system)
        ctx.setPositions(np.asarray(xyz_nm))
        mm.LocalEnergyMinimizer.minimize(ctx, tolerance, 0)
        pos = ctx.getState(getPositions=True).getPositions(asNumpy=True)
        return np.array(pos.value_in_unit(unit.nanometer))

    def describe(self) -> dict:
        ff = self.target.doc["forcefield"]
        prov = self.target.doc.get("provenance", {})
        return {
            "model": "fixed charge, tools/oracle (OpenMM Reference, vacuum, no cutoff)",
            "forcefield": ff.get("name"),
            "charge_source": [s for s in prov.get("sources", []) if "charge" in s.get("what", "").lower()],
            "scale_14_lj": ff["scale_14_lj"], "scale_14_coulomb": ff["scale_14_coulomb"],
            "charges_e": [a["charge_e"] for a in self.target.doc["molecule_types"][self.target.molecule]["atoms"]],
        }  # fmt: skip


def rest_model(target: Target, quads: Sequence[Quad]) -> RestModel:
    """The RestModel for a target package: fixed charge now; Drude packages need DRUDE_HOOK."""
    if "drude" in target.doc.get("forcefield", {}):
        raise NotImplementedError(DRUDE_HOOK)
    return FixedChargeRest(target, quads)


# --- scans ---------------------------------------------------------------------------------------
@dataclass
class Scan:
    name: str
    molecule: str
    phi_deg: np.ndarray
    xyz_nm: np.ndarray  # (P, N, 3)
    e_qm_kjmol: np.ndarray  # (P,), any constant offset
    source: dict


def read_scan(
    path: Path, target: Target, energy: str = "energy", allow_smoke: bool = False
) -> Scan:
    """The primary points of a tools/qm/torsion_scan.py result, in the target's atom order."""
    raw = path.read_bytes()
    doc = json.loads(raw)
    if doc.get("smoke") and not allow_smoke:
        raise ValueError(
            f"{path.name} is a smoke test (levels overridden); refused without allow_smoke"
        )
    if doc["species"] != target.molecule or doc["names"] != target.names:
        raise ValueError(
            f"{path.name}: atoms {doc['species']} {doc['names']} differ from the target's"
        )
    rows = sorted(doc["points"]["primary"].values(), key=lambda r: r["phi_deg"])
    if energy == "energy" and any("energy" not in r for r in rows):
        raise ValueError(
            f"{path.name}: a point lacks its single point; run torsion_scan.py again without --no-energy"
        )
    e = [
        r["energy"]["energy_hartree"] if energy == "energy" else r["opt"]["energy_hartree"]
        for r in rows
    ]
    level = doc["scan"]["energy_level" if energy == "energy" else "geom_level"]
    return Scan(doc["scan"]["name"], target.molecule, np.array([r["phi_deg"] for r in rows]),
                np.array([r["opt"]["xyz_angstrom"] for r in rows]) / 10.0, np.array(e) * KJMOL_PER_HARTREE,
                {"file": path.name, "sha256": hashlib.sha256(raw).hexdigest(), "level": level,
                 "smoke": bool(doc.get("smoke")), "points": len(rows)})  # fmt: skip


# --- the fit -------------------------------------------------------------------------------------
@dataclass
class Problem:
    """One target molecule: its model, its parameter sets (local indices) and its scans."""

    target: Target
    rest: RestModel
    sets: dict[str, list[Quad]]
    scans: list[Scan]
    restrained: list[Quad]
    held_out: list[str]


def make_problem(target: Target, sets_by_name: dict[str, list[Sequence[str]]], scans: list[Scan],
                 restrain: str, held_out: Sequence[str] = (), rest: RestModel | None = None) -> Problem:  # fmt: skip
    sets = {s: [resolve(target.names, a) for a in quads] for s, quads in sets_by_name.items()}
    allq = [q for qs in sets.values() for q in qs]
    if restrain == "refitted":
        restrained = list(dict.fromkeys(allq))
        missing = rotatable_heavy_bonds(target.elements, target.bonds) - {
            frozenset(q[1:3]) for q in allq
        }
        if missing:
            raise ValueError(f"{target.molecule}: rotatable heavy-atom bonds without a restraint: "
                             f"{[sorted(target.names[i] for i in b) for b in missing]}")  # fmt: skip
    else:
        restrained = heavy_torsions(target.elements, target.bonds)
    for s in scans:
        if s.molecule != target.molecule:
            raise ValueError(f"scan {s.name} is of {s.molecule}, not {target.molecule}")
    return Problem(
        target, rest or rest_model(target, allq), sets, scans, restrained, list(held_out)
    )


def _rows(problems: list[Problem], set_names: list[str], V: np.ndarray, cfg: FitConfig,
          starts: dict[tuple[str, int], np.ndarray]) -> list[dict]:  # fmt: skip
    """Per QM point: the geometry used, E_rest, the basis row and the restraint deviation.

    The relaxation starts from the point's geometry of the previous iteration (`starts`, updated
    here), or from the QM geometry in the first; the restraint targets are always the QM values."""
    col = {s: k for k, s in enumerate(set_names)}
    out = []
    for p in problems:
        torsions = [
            (q, dict(zip(cfg.orders, V[col[s]], strict=True)))
            for s, qs in p.sets.items()
            for q in qs
        ]
        for scan in p.scans:
            for n, (phi, x_qm, e_qm) in enumerate(
                zip(scan.phi_deg, scan.xyz_nm, scan.e_qm_kjmol, strict=True)
            ):
                targets = [(q, dihedral_rad(x_qm, q)) for q in p.restrained]
                if cfg.geometry == "mm-relaxed":
                    x0 = starts.get((scan.name, n), x_qm)
                    x = p.rest.relax(
                        x0, targets, torsions, cfg.restraint_k_kjmol_rad2, cfg.minimizer_tolerance
                    )
                    starts[(scan.name, n)] = x
                else:
                    x = np.asarray(x_qm)
                basis = np.zeros((len(set_names), len(cfg.orders)))
                for s, qs in p.sets.items():
                    for q in qs:
                        basis[col[s]] += fourier_basis(dihedral_rad(x, q), cfg.orders)
                dev = max(abs(wrap_deg(math.degrees(dihedral_rad(x, q) - t))) for q, t in targets)
                out.append({"problem": p, "scan": scan.name, "phi_deg": float(phi), "e_qm": float(e_qm),
                            "e_rest": p.rest.energy(x), "basis": basis.ravel(), "dev_deg": dev, "xyz_nm": x})  # fmt: skip
    return out


def _solve(
    rows: list[dict], scan_names: list[str], n_v: int, weights: np.ndarray
) -> tuple[np.ndarray, np.ndarray]:
    """Weighted least squares for [V..., offsets...]; refuses an under-determined problem."""
    a = np.zeros((len(rows), n_v + len(scan_names)))
    y = np.zeros(len(rows))
    for r_i, r in enumerate(rows):
        a[r_i, :n_v] = r["basis"]
        a[r_i, n_v + scan_names.index(r["scan"])] = 1.0
        y[r_i] = r["e_qm"] - r["e_rest"]
    sw = np.sqrt(weights)
    aw, yw = a * sw[:, None], y * sw
    if np.linalg.matrix_rank(aw) < a.shape[1]:
        raise ValueError(
            "the fit is under-determined: a parameter set does not vary independently of the offsets"
        )
    sol = np.linalg.lstsq(aw, yw, rcond=None)[0]
    return sol, a @ sol - y  # residual = model − QM, model = E_rest + torsions + offset


def fit(problems: list[Problem], cfg: FitConfig) -> dict:
    """Fit the parameter sets of all problems jointly (sets with the same name are shared)."""
    set_names = sorted({s for p in problems for s in p.sets})
    scan_names = [s.name for p in problems for s in p.scans]
    if len(set(scan_names)) != len(scan_names):
        raise ValueError(f"scan names must be unique: {scan_names}")
    # QM energies relative to each molecule's lowest point (keeps the numbers small; offsets absorb it)
    e_min = {p.target.molecule: min(float(s.e_qm_kjmol.min()) for s in p.scans) for p in problems}
    rel = {s.name: s.e_qm_kjmol - e_min[p.target.molecule] for p in problems for s in p.scans}
    rel_scans = [dataclasses.replace(s, e_qm_kjmol=rel[s.name]) for p in problems for s in p.scans]
    problems = [dataclasses.replace(p, scans=[s for s in rel_scans if s.molecule == p.target.molecule])
                for p in problems]  # fmt: skip
    n_v = len(set_names) * len(cfg.orders)
    V = np.zeros((len(set_names), len(cfg.orders)))
    history = []
    starts: dict[tuple[str, int], np.ndarray] = {}
    for it in range(cfg.max_iterations):
        rows = _rows(problems, set_names, V, cfg, starts)
        w = np.array([1.0 if r["e_qm"] <= cfg.full_below_kjmol else cfg.weight_above for r in rows])
        sol, resid = _solve(rows, scan_names, n_v, w)
        V_new = sol[:n_v].reshape(V.shape)
        dv = float(np.max(np.abs(V_new - V)))
        history.append({"iteration": it, "max_dv_kjmol": dv,
                        "max_restraint_deviation_deg": max(r["dev_deg"] for r in rows)})  # fmt: skip
        V = V_new
        if cfg.geometry == "qm" or dv < cfg.convergence_kjmol:
            break
    else:
        raise RuntimeError(f"no convergence in {cfg.max_iterations} iterations: {history[-3:]}")
    # V is the fit to the geometries relaxed with the previous V; they agree to the tolerance
    offsets = dict(zip(scan_names, sol[n_v:].tolist(), strict=True))
    low = np.array([r["e_qm"] <= cfg.bands["rmse_below_kjmol"] for r in rows])
    sets_out = {}
    for k, s in enumerate(set_names):
        quads = {p.target.molecule: [[p.target.names[i] for i in q] for q in p.sets[s]]
                 for p in problems if s in p.sets}  # fmt: skip
        sets_out[s] = {"v_kjmol": v_params(V[k], cfg.orders), "quadruples": quads}
    residuals = [
        {"scan": r["scan"], "phi_deg": r["phi_deg"], "e_qm_rel_kjmol": r["e_qm"], "residual_kjmol": float(d),
         "weight": float(wi), "restraint_deviation_deg": r["dev_deg"]}
        for r, d, wi in zip(rows, resid, w, strict=True)
    ]  # fmt: skip
    below = f"below_{cfg.bands['rmse_below_kjmol']:g}"
    out = {
        "tool": "tools/ffcheck/torsion_fit.py",
        "design": "docs/design/R1-t-torsions.md",
        "config": cfg.record(),
        "form": cfg.form,
        "orders": list(cfg.orders),
        "sets": sets_out,
        "molecules": {},
        "offsets_kjmol": offsets,
        "iterations": history,
        "rmse_kjmol": {
            "all": float(np.sqrt(np.mean(resid**2))),
            below: float(np.sqrt(np.mean(resid[low] ** 2))) if low.any() else None,
            "weighted": float(np.sqrt(np.sum(w * resid**2) / np.sum(w))),
        },
        "residuals": residuals,
    }
    for p in problems:
        mt = p.target.doc["molecule_types"][p.target.molecule]
        allq = [q for qs in p.sets.values() for q in qs]
        out["molecules"][p.target.molecule] = {
            "names": p.target.names,
            "target": {"package_system_json_sha256": p.target.sha256, **p.rest.describe()},
            "sets": {s: [[p.target.names[i] for i in q] for q in qs] for s, qs in p.sets.items()},
            "removed": removed_terms(mt, allq),
            "restrained": [[p.target.names[i] for i in q] for q in p.restrained],
            "scans": [s.source | {"name": s.name} for s in p.scans],
            "qm_lowest_kjmol": e_min[p.target.molecule],
            "held_out": p.held_out,
        }
    return out


# --- apply (the M1-t transform) --------------------------------------------------------------------
def apply_torsions(doc: dict, fit_rec: dict, fit_sha256: str | None = None) -> tuple[dict, dict]:
    """The package document with, in every molecule type the fit covers, the removed terms replaced by
    the fitted opls-fourier terms (by atom name), and a record appended to provenance.transforms."""
    new = json.loads(json.dumps(doc))
    applied = {}
    for mol, rec in fit_rec["molecules"].items():
        if mol not in new["molecule_types"]:
            continue
        mt = new["molecule_types"][mol]
        names = [a["name"] for a in mt["atoms"]]
        if names != rec["names"]:
            raise ValueError(f"{mol}: atom names differ from the fit's")
        quads = {s: [resolve(names, a) for a in qs] for s, qs in rec["sets"].items()}
        allq = [q for qs in quads.values() for q in qs]
        if removed_terms(mt, allq) != rec["removed"]:
            raise ValueError(
                f"{mol}: the package's terms on the refitted bonds differ from the fit target's"
            )
        el = [a["element"] for a in mt["atoms"]]
        kept = [d for d in mt["dihedrals"] if not is_refitted(d["atoms"], allq, el)]
        added = [{"atoms": list(q), "form": "opls-fourier", "params": dict(fit_rec["sets"][s]["v_kjmol"])}
                 for s, qs in quads.items() for q in qs]  # fmt: skip
        mt["dihedrals"] = kept + added
        applied[mol] = {"removed": rec["removed"],
                        "added": [{"atoms": [names[i] for i in d["atoms"]], "form": d["form"], "params": d["params"]}
                                  for d in added]}  # fmt: skip
    if not applied:
        raise ValueError(
            f"the package holds none of the fit's molecules {sorted(fit_rec['molecules'])}"
        )
    transform = {
        "kind": "torsion_replace",
        "tool": "tools/ffcheck/torsion_fit.py",
        "design": "docs/design/R1-t-torsions.md §4",
        "fit_sha256": fit_sha256,
        "fit_targets": {
            m: r["target"]["package_system_json_sha256"] for m, r in fit_rec["molecules"].items()
        },
        "molecules": applied,
        "note": "diagnostic transform (M1-t); fitted values are run data, not a template",
    }
    new.setdefault("provenance", {}).setdefault("transforms", []).append(transform)
    return new, transform


# --- CLI -----------------------------------------------------------------------------------------
def git_state() -> dict:
    def run(*args: str) -> str | None:
        try:
            return subprocess.run(
                ["git", *args], cwd=ROOT, capture_output=True, text=True, check=True
            ).stdout.strip()
        except (OSError, subprocess.CalledProcessError):
            return None

    # the code this fit runs, untracked files included
    paths = ("tools/ffcheck/*.py", "tools/ffcheck/*.toml", "tools/oracle/oracle.py")
    status = run("status", "--porcelain", "--", *paths, "tools/qm/pol_r1_common.py")
    return {
        "git_head": run("rev-parse", "HEAD"),
        "git_dirty": None if status is None else len(status.splitlines()),
    }


def cmd_fit(a) -> int:
    cfg = load_config(a.config)
    problems = []
    files = [Path(f) for f in a.scans]
    for spec in a.target:
        mol, _, pkg = spec.partition("=")
        if mol not in cfg.molecules:
            raise SystemExit(f"{mol}: no [molecule.{mol}] in {a.config}")
        target = load_target(Path(pkg))
        if target.molecule != mol:
            raise SystemExit(f"{pkg} holds {target.molecule}, not {mol}")
        mine = [f for f in files if json.loads(f.read_text())["species"] == mol]
        scans = [read_scan(f, target, cfg.energy, a.allow_smoke) for f in mine]
        want = set(cfg.molecules[mol]["scans"])
        if {s.name for s in scans} != want:
            raise SystemExit(
                f"{mol}: scans {sorted(s.name for s in scans)}, the config wants {sorted(want)}"
            )
        problems.append(make_problem(target, cfg.molecules[mol]["sets"], scans, cfg.restrain,
                                     cfg.molecules[mol].get("held_out", [])))  # fmt: skip
    out = fit(problems, cfg)
    out["provenance"] = {"openmm": mm.version.version, **git_state(), "argv": sys.argv[1:],
                         "created_utc": datetime.datetime.now(datetime.UTC).strftime("%Y-%m-%dT%H:%M:%SZ")}  # fmt: skip
    if any(s.source["smoke"] for p in problems for s in p.scans):
        out["smoke"] = True
    a.out.write_text(json.dumps(out, indent=1) + "\n")
    for s, rec in out["sets"].items():
        print(s, {k: round(v, 4) for k, v in rec["v_kjmol"].items()})
    print(
        "rmse_kjmol", {k: None if v is None else round(v, 4) for k, v in out["rmse_kjmol"].items()}
    )
    print("iterations", len(out["iterations"]), "max restraint deviation (deg)",
          round(out["iterations"][-1]["max_restraint_deviation_deg"], 5))  # fmt: skip
    return 0


def cmd_apply(a) -> int:
    raw = a.fit.read_bytes()
    doc = json.loads((a.package / "system.json").read_text())
    new, _ = apply_torsions(doc, json.loads(raw), hashlib.sha256(raw).hexdigest())
    if a.out.exists():
        raise SystemExit(f"{a.out} exists")
    shutil.copytree(a.package, a.out)
    (a.out / "system.json").write_text(json.dumps(new, indent=1, allow_nan=False) + "\n")
    print(f"wrote {a.out}")
    return 0


def main(argv: Sequence[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    f = sub.add_parser("fit", help="fit the torsions of one or more molecules")
    f.add_argument(
        "--target", action="append", required=True, help="MOLECULE=PACKAGE (one-molecule package)"
    )
    f.add_argument(
        "--scans", nargs="+", required=True, help="tools/qm/torsion_scan.py result files"
    )
    f.add_argument("--out", type=Path, required=True)
    f.add_argument("--config", type=Path, default=CONFIG)
    f.add_argument(
        "--allow-smoke",
        action="store_true",
        help="accept smoke-test scans (tests of the tool only)",
    )
    p = sub.add_parser("apply", help="write a package with the fitted torsions (M1-t transform)")
    p.add_argument("--fit", type=Path, required=True)
    p.add_argument("--package", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    a = ap.parse_args(argv)
    return cmd_fit(a) if a.cmd == "fit" else cmd_apply(a)


if __name__ == "__main__":
    raise SystemExit(main())
