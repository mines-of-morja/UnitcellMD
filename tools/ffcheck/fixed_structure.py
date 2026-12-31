"""Energies at fixed structure: intermolecular terms per molecule on stored liquid frames, and single molecules in
the gas phase, for fixed-charge and Drude packages (spec 0.1 and 0.2). Validation only, like `tools/oracle`, whose
package translation it uses; OpenMM Reference platform (double precision).

    tools/oracle/.venv/bin/python tools/ffcheck/fixed_structure.py terms PACKAGE FRAMES.npz --out terms.json \\
        [--composition REFERENCE.ucsys] [--cutoff-nm 1.4] [--ewald-tolerance 1e-5] [--no-tail] [--frames 0,5]
    tools/oracle/.venv/bin/python tools/ffcheck/fixed_structure.py gas PACKAGE [--positions X.npy] [--minimize] \\
        --out gas.json

`FRAMES.npz` holds `times_ps` (F,), `positions_nm` (F, N, 3, molecules whole: checked) and `boxes_nm` (F, 3, 3), the format of
`studies/2026-12-21_m1-emc-cohesion-terms` (D2).

**Liquid (`terms`).** Per frame, every term T: E_inter,T = E_liquid,T − Σ_molecules E_molecule-alone,T, each molecule
alone in its own liquid conformation without a box (D2's method).
- Coulomb (PME) and LJ (truncated at the cutoff) as in the runs; the analytic LJ tail of the frame's box is added to
  the LJ part (`--no-tail` leaves it out).
- **Drude packages:** the Drude particles are relaxed self-consistently (SCF) at fixed atoms, in the liquid and in
  every molecule alone. The split is the usual one:
  - `coulomb` is the permanent part, the q′ package without Drude particles (equal to the Drude package with every
    Drude particle on its core, system-package.md §5.4);
  - `induction` = E_SCF − E_permanent, the change of every electrostatic term plus the springs. Its intermolecular
    part is the liquid's minus the sum of the molecules' own (intramolecular) induction. It is not SAPT's induction and
    may be positive: it also holds the energy of the dipoles that each molecule induces in itself with the other
    molecules, which is electrostatics (split: studies/2026-12-31_r1-conformers-pairs, `induction_split`).
- **Variants:** `--composition REF` puts the molecule types and force field of PACKAGE on the frames of REF (its
  components and box): the same molecules, atom by atom (names, elements, masses, bond graph), other parameters.
  PACKAGE may hold any count of molecules.
- Bonded terms must cancel and LJ must not change between the permanent and the SCF evaluation; both are reported
  as checks.

**Gas phase (`gas`).** One molecule (the package's first molecule if it holds several), no box, no cutoff: the
single point at given positions and, with `--minimize`, the local minimum (L-BFGS of all particles, Drude particles
included, then the SCF at the minimum). `gas_phase()` takes extra OpenMM forces (e.g. dihedral restraints for a
torsion scan); their energy is reported apart and left out of the terms.

**SCF.** Fixed-point iteration d ← d + F_D/k on the Drude particles (the field at fixed atoms), with Anderson
mixing, until every Drude particle feels less than `scf_tolerance` (default 1 kJ mol⁻¹ nm⁻¹). The energy error is
second order: Σ|F_D|²/(2k), below 1.2·10⁻⁶ kJ/mol per Drude particle at k = 418 400 kJ mol⁻¹ nm⁻². A failure to
converge is an error, never a silent result.

Units: nm, kJ/mol, e, ps (the spec's).
"""

from __future__ import annotations

import argparse
import copy
import dataclasses
import json
import math
import sys
import time
from collections.abc import Callable, Sequence
from pathlib import Path

import numpy as np
import openmm as mm
from openmm import unit

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "oracle"))
import oracle

SCF_TOLERANCE = 1.0  # kJ mol⁻¹ nm⁻¹, max |F| on a Drude particle (numerical setting; module docstring)
SCF_MAX_ITERATIONS = 500
ANDERSON_DEPTH = 6
BONDED = ("bond", "angle", "dihedral", "improper")
ELECTROSTATIC = ("coulomb", "drude_spring", "thole", "tang_toennies")


class ScfError(RuntimeError):
    """The Drude particles did not converge."""


# --- packages ----------------------------------------------------------------------------------------------------


def read_document(path: Path) -> dict:
    return json.loads((Path(path) / "system.json").read_text(encoding="utf-8"))


def _same_molecule(a: dict, b: dict, name: str) -> None:
    """The two molecule-type blocks describe the same molecule atom by atom; ValueError otherwise."""
    if len(a["atoms"]) != len(b["atoms"]):
        raise ValueError(f"{name}: {len(a['atoms'])} atoms against {len(b['atoms'])}")
    for x, y in zip(a["atoms"], b["atoms"], strict=True):
        if x["name"] != y["name"] or x["element"] != y["element"] or abs(x["mass_amu"] - y["mass_amu"]) > 1e-9:
            raise ValueError(f"{name}: atom {x['name']}/{x['element']} against {y['name']}/{y['element']}")
    bonds_a = sorted(tuple(sorted(bd["atoms"])) for bd in a["bonds"])
    bonds_b = sorted(tuple(sorted(bd["atoms"])) for bd in b["bonds"])
    if bonds_a != bonds_b:
        raise ValueError(f"{name}: the bond graphs differ")


def recompose(model: dict, reference: dict) -> dict:
    """`model`'s molecule types and force field on `reference`'s components, box and periodicity.

    Every molecule type that `reference` uses must be in `model` with the same atoms (names, elements, masses, in
    order) and bonds. The spec version is the model's (a Drude model stays 0.2).
    """
    out = copy.deepcopy(model)
    for comp in reference["components"]:
        name = comp["molecule_type"]
        if name not in model["molecule_types"]:
            raise ValueError(f"the model has no molecule type {name!r} (it has {sorted(model['molecule_types'])})")
        _same_molecule(model["molecule_types"][name], reference["molecule_types"][name], name)
    out["components"] = copy.deepcopy(reference["components"])
    out["atom_count"] = reference["atom_count"]
    out["cell_nm"] = copy.deepcopy(reference["cell_nm"])
    if "periodicity" in reference:
        out["periodicity"] = copy.deepcopy(reference["periodicity"])
    out["name"] = f"{model.get('name', 'model')} on {reference.get('name', 'reference')}"
    return out


def single_molecule(doc: dict, molecule_type: str | None = None) -> oracle.Topology:
    """One molecule of `doc` (its first component's type by default), without a box: same parameters, exclusions,
    1-4 pairs, Drude particles and K_LJ (the type pair (A, A) applies to its intramolecular pairs, §5.5)."""
    name = molecule_type or doc["components"][0]["molecule_type"]
    n = len(doc["molecule_types"][name]["atoms"])
    one = {**doc, "components": [{"molecule_type": name, "count": 1}], "cell_nm": None, "atom_count": n,
           "periodicity": [False, False, False]}  # fmt: skip
    if not any("drude" in a for a in doc["molecule_types"][name]["atoms"]):
        # a non-polarizable molecule of a polarizable package: no forcefield.drude (§5.4: iff an atom has a block)
        one["forcefield"] = {k: v for k, v in doc["forcefield"].items() if k != "drude"}
    return oracle.topology_from_document(one, np.zeros((n, 3)))


def permanent(top: oracle.Topology) -> oracle.Topology:
    """The same package without Drude particles: q′ only (§5.4: equal to all Drude particles on their cores)."""
    return dataclasses.replace(top, drude=None)


# --- SCF ---------------------------------------------------------------------------------------------------------


def _context(system: mm.System, platform: str = "Reference") -> mm.Context:
    return mm.Context(system, mm.VerletIntegrator(0.001), mm.Platform.getPlatformByName(platform))


ELECTROSTATIC_GROUPS = {5, 8, 9, 10}  # coulomb, drude_spring, thole, tang_toennies (oracle.TERMS, DRUDE_TERMS)


def _drude_forces(context: mm.Context, first: int) -> np.ndarray:
    """Forces on the Drude particles; only the electrostatic groups act on them (no LJ, no bonded term, §5.4)."""
    f = context.getState(getForces=True, groups=ELECTROSTATIC_GROUPS).getForces(asNumpy=True)
    return np.asarray(f.value_in_unit(unit.kilojoule_per_mole / unit.nanometer))[first:]


@dataclasses.dataclass
class ScfResult:
    displacement_nm: np.ndarray  # (P, 3), Drude particle − core
    iterations: int
    max_force: float  # kJ mol⁻¹ nm⁻¹ on a Drude particle at the end


def relax_drudes(context: mm.Context, top: oracle.Topology, atom_positions_nm: np.ndarray,
                 displacement_nm: np.ndarray | None = None, *, tolerance: float = SCF_TOLERANCE,
                 max_iterations: int = SCF_MAX_ITERATIONS) -> ScfResult:  # fmt: skip
    """Relax the Drude particles of `context` (a system of `top`) at fixed atoms; the context keeps the result.

    Iteration map g(d) = d + F_D(d)/k (the induced displacement in the field at d), accelerated by Anderson mixing
    over the last ANDERSON_DEPTH steps; stops when max |F_D| < tolerance. Raises ScfError otherwise.
    """
    dr = top.drude
    assert dr is not None
    x = np.asarray(atom_positions_nm, dtype=float)
    d = np.zeros((len(dr.atom), 3)) if displacement_nm is None else np.array(displacement_nm, dtype=float)
    k = dr.k_kjmol_nm2[:, None]
    hist_d: list[np.ndarray] = []
    hist_r: list[np.ndarray] = []
    for it in range(max_iterations + 1):
        context.setPositions(oracle.extended_positions(top, x, d))
        f = _drude_forces(context, top.n_atoms)
        fmax = float(np.sqrt((f**2).sum(axis=1)).max())
        if not math.isfinite(fmax):
            raise ScfError(f"non-finite force on a Drude particle at iteration {it}")
        if fmax < tolerance:
            return ScfResult(d, it, fmax)
        r = (f / k).ravel()  # residual g(d) − d
        hist_d.append(d.ravel().copy())
        hist_r.append(r)
        if len(hist_d) > ANDERSON_DEPTH + 1:
            hist_d.pop(0)
            hist_r.pop(0)
        if len(hist_d) == 1:
            d = d + f / k
            continue
        dr_ = np.array([hist_r[m + 1] - hist_r[m] for m in range(len(hist_r) - 1)]).T
        dd = np.array([hist_d[m + 1] - hist_d[m] for m in range(len(hist_d) - 1)]).T
        gamma, *_ = np.linalg.lstsq(dr_, r, rcond=None)
        d = (d.ravel() + r - (dd + dr_) @ gamma).reshape(d.shape)
    raise ScfError(f"no convergence after {max_iterations} iterations: max |F_D| = {fmax:.3g} kJ/mol/nm")


# --- evaluation --------------------------------------------------------------------------------------------------


@dataclasses.dataclass
class Evaluator:
    """Contexts of one topology: the permanent (q′) model and, for a Drude package, the polarizable one.

    LJ and bonded terms act on the atoms only, so they are evaluated once, in the permanent model; the polarizable
    context evaluates only the electrostatic groups (`ELECTROSTATIC_GROUPS`). With `scf_platform="CPU"` the Drude
    particles are first relaxed on OpenMM's CPU platform (multithreaded, single-precision pair forces) to
    `CPU_PRECONVERGE` × the tolerance; the Reference context then continues to the tolerance in double precision,
    and every reported energy is the Reference platform's.
    """

    top: oracle.Topology
    perm_system: mm.System
    perm: mm.Context
    pol_system: mm.System | None
    pol: mm.Context | None
    pol_fast: mm.Context | None = None

    @classmethod
    def make(cls, top: oracle.Topology, *, cutoff_nm: float | None = None, ewald_tolerance: float = 1e-5,
             extra_forces: Sequence[mm.Force] = (), scf_platform: str = "Reference") -> Evaluator:  # fmt: skip
        def build(t: oracle.Topology) -> mm.System:
            s = oracle.molecular_system(t, cutoff_nm=cutoff_nm, lj_mode="truncate", ewald_tolerance=ewald_tolerance)
            for f in extra_forces:
                g = copy.deepcopy(f)
                g.setForceGroup(EXTRA_GROUP)
                s.addForce(g)
            return s

        ps = build(permanent(top))
        if top.drude is None:
            return cls(top, ps, _context(ps), None, None)
        qs = build(top)
        fast = _context(qs, "CPU") if scf_platform == "CPU" else None
        return cls(top, ps, _context(ps), qs, _context(qs), fast)

    def evaluate(self, atom_positions_nm: np.ndarray, cell_nm: np.ndarray | None = None, *,
                 scf_tolerance: float = SCF_TOLERANCE, displacement_nm: np.ndarray | None = None) -> dict:  # fmt: skip
        """Terms of the permanent model; for a Drude package also the electrostatic terms of the SCF state, their
        `total` (the permanent total with the electrostatics replaced) and `induction` = E_SCF − E_perm (kJ/mol)."""
        contexts = [c for c in (self.perm, self.pol, self.pol_fast) if c is not None]
        if cell_nm is not None:
            for c in contexts:
                c.setPeriodicBoxVectors(*(mm.Vec3(*row) for row in cell_nm))
        self.perm.setPositions(atom_positions_nm)
        perm = _terms(self.perm, self.perm_system)
        out: dict = {"permanent": perm}
        if self.pol is None:
            out["induction"] = 0.0
            return out
        d0 = displacement_nm
        fast_iterations = 0
        if self.pol_fast is not None:
            pre = relax_drudes(self.pol_fast, self.top, atom_positions_nm, d0,
                               tolerance=CPU_PRECONVERGE * scf_tolerance)  # fmt: skip
            d0, fast_iterations = pre.displacement_nm, pre.iterations
        scf = relax_drudes(self.pol, self.top, atom_positions_nm, d0, tolerance=scf_tolerance)
        elec = {}
        for g in sorted(ELECTROSTATIC_GROUPS):
            e = self.pol.getState(getEnergy=True, groups={g}).getPotentialEnergy()
            name = oracle.TERMS.get(g) or oracle.DRUDE_TERMS[g]
            elec[name] = float(e.value_in_unit(unit.kilojoule_per_mole))
        elec["total"] = perm["total"] - perm["coulomb"] + sum(elec.values())
        out["scf"] = elec
        out["induction"] = elec["total"] - perm["total"]
        out["scf_iterations"] = scf.iterations
        out["scf_iterations_cpu"] = fast_iterations
        out["scf_max_force"] = scf.max_force
        out["displacement_nm"] = scf.displacement_nm
        return out


CPU_PRECONVERGE = 10.0  # the CPU platform relaxes to 10 × the tolerance (its single-precision floor is about 1.6 kJ/mol/nm
# on a 500-EMC frame); Reference then continues in double


EXTRA_GROUP = 20  # extra forces (restraints): reported apart, not in the terms


def _terms(context: mm.Context, system: mm.System) -> dict[str, float]:
    t = oracle.context_energy_terms(context, system)
    groups = {system.getForce(k).getForceGroup() for k in range(system.getNumForces())}
    if EXTRA_GROUP in groups:
        e = context.getState(getEnergy=True, groups={EXTRA_GROUP}).getPotentialEnergy()
        t["extra"] = float(e.value_in_unit(unit.kilojoule_per_mole))
        t["total"] -= t["extra"]
    return t


def _molecule_slices(top: oracle.Topology) -> list[tuple[int, int, int]]:
    """(start, stop, molecule type) of every molecule, in canonical order."""
    assert top.molecule_index is not None and top.molecule_type_index is not None
    out = []
    starts = np.flatnonzero(np.diff(np.concatenate([[-1], top.molecule_index])))
    stops = np.concatenate([starts[1:], [top.n_atoms]])
    for a, b in zip(starts, stops, strict=True):
        out.append((int(a), int(b), int(top.molecule_type_index[a])))
    return out


def frame_terms(liquid: Evaluator, alone: dict[int, Evaluator], x: np.ndarray, cell_nm: np.ndarray | None,
                cutoff_nm: float, tail: bool, scf_tolerance: float = SCF_TOLERANCE) -> dict:  # fmt: skip
    """Intermolecular energy of one frame (kJ/mol, whole box): every term, `induction`, the LJ tail and checks."""
    top = liquid.top
    liq = liquid.evaluate(x, cell_nm, scf_tolerance=scf_tolerance)
    sums: dict[str, float] = {}
    ind_alone = 0.0
    iters = []
    for a, b, m in _molecule_slices(top):
        r = alone[m].evaluate(x[a:b], scf_tolerance=scf_tolerance)
        for name, value in r["permanent"].items():
            sums[name] = sums.get(name, 0.0) + value
        ind_alone += r["induction"]
        iters.append(r.get("scf_iterations", 0))
    perm = liq["permanent"]
    row = {name: perm[name] - sums[name] for name in perm}
    row["induction"] = liq["induction"] - ind_alone
    row["lj_tail"] = oracle.lj_tail_energy(top, cutoff_nm, cell_nm) if tail else 0.0
    row["alone_total_sum"] = sums["total"] + ind_alone  # Σ E_molecule-alone (SCF for Drude), for relaxation
    row["liquid_induction"] = liq["induction"]
    row["alone_induction_sum"] = ind_alone
    if "scf" in liq:
        row["checks"] = {
            "scf_iterations_liquid": liq["scf_iterations"],
            "scf_iterations_liquid_cpu": liq["scf_iterations_cpu"],
            "scf_max_force_liquid": liq["scf_max_force"],
            "scf_iterations_alone_max": max(iters),
        }
        row["liquid_scf_terms"] = {t: liq["scf"].get(t, 0.0) for t in ELECTROSTATIC}
    return row


def per_molecule(rows: list[dict], n_molecules: int) -> dict[str, float]:
    """Frame means per molecule (kJ/mol): coulomb, lj (with 1-4, which cancels, and the tail), induction, total."""
    coul = np.mean([r["coulomb"] for r in rows]) / n_molecules
    lj = np.mean([r["lj"] + r["lj14"] + r["lj_tail"] for r in rows]) / n_molecules
    ind = np.mean([r["induction"] for r in rows]) / n_molecules
    alone = np.mean([r["alone_total_sum"] for r in rows]) / n_molecules
    bonded = max(abs(r[t]) for r in rows for t in BONDED)
    return {"coulomb": float(coul), "lj": float(lj), "induction": float(ind), "total": float(coul + lj + ind),
            "molecule_alone_mean": float(alone), "bonded_max_abs": float(bonded)}  # fmt: skip


def _check_whole(top: oracle.Topology, x: np.ndarray, cell_nm: np.ndarray, frame: int) -> None:
    """Every molecule alone is evaluated at its stored coordinates, so it must be whole: a bond (or constraint) longer
    than half the narrowest width of the cell can only be one split by the periodic boundary."""
    a, b, c = np.asarray(cell_nm, dtype=float)
    volume = abs(float(np.dot(a, np.cross(b, c))))
    width = min(volume / float(np.linalg.norm(np.cross(u, v))) for u, v in ((b, c), (c, a), (a, b)))
    pairs = [(i, j) for i, j, *_ in top.bonds] + [(i, j) for i, j, _ in top.constraints]
    if not pairs:
        return
    i, j = np.asarray(pairs).T
    longest = float(np.max(np.linalg.norm(x[i] - x[j], axis=1)))
    if longest >= width / 2:
        raise ValueError(f"frame {frame}: a bond of {longest:.3f} nm in a cell {width:.3f} nm wide; the frames must "
                         "hold whole molecules (unwrap them first)")  # fmt: skip


def liquid_terms(model_doc: dict, frames: dict, *, reference_doc: dict | None = None, cutoff_nm: float = 1.4,
                 ewald_tolerance: float = 1e-5, tail: bool = True, select: Sequence[int] | None = None,
                 scf_tolerance: float = SCF_TOLERANCE, scf_platform: str = "Reference", box: str = "frames",
                 log: Callable[[str], None] | None = None) -> dict:  # fmt: skip
    """Per-frame intermolecular terms and their means per molecule, for `model_doc` on `frames` (module docstring).

    `box="package"` (constant-volume frames) evaluates every frame in the package's cell, after checking that the
    stored box agrees with it to 1e-5 nm (trajectories store it in float32); `"frames"` uses each frame's box.
    """
    doc = recompose(model_doc, reference_doc) if reference_doc is not None else model_doc
    n_atoms = doc["atom_count"]
    positions = np.asarray(frames["positions_nm"], dtype=float)
    if positions.shape[1] != n_atoms:
        raise ValueError(f"the frames hold {positions.shape[1]} atoms, the package {n_atoms}")
    top = oracle.topology_from_document(doc, positions[0])
    if box not in ("frames", "package"):
        raise ValueError(f"box {box!r}")
    periodic = top.cell_nm is not None  # a package without a box: a cluster, no cutoff, no tail (tests)
    tail = tail and periodic
    liquid = Evaluator.make(top, cutoff_nm=cutoff_nm if periodic else None, ewald_tolerance=ewald_tolerance,
                            scf_platform=scf_platform)  # fmt: skip
    types = sorted({m for _, _, m in _molecule_slices(top)})
    alone = {m: Evaluator.make(single_molecule(doc, top.molecule_type_names[m])) for m in types}
    rows = []
    idx = range(len(positions)) if select is None else select
    for f in idx:
        t0 = time.perf_counter()
        cell = np.asarray(frames["boxes_nm"][f], dtype=float) if periodic else None
        if periodic and box == "package":
            if not np.allclose(cell, top.cell_nm, atol=1e-5, rtol=0.0):
                raise ValueError(f"frame {f}: the box differs from the package's by more than 1e-5 nm")
            cell = top.cell_nm
        if periodic:
            _check_whole(top, positions[f], cell, f)
        row = frame_terms(liquid, alone, positions[f], cell, cutoff_nm, tail, scf_tolerance)
        row["time_ps"] = float(frames["times_ps"][f])
        row["frame"] = int(f)
        row["seconds"] = time.perf_counter() - t0
        rows.append(row)
        if log:
            log(f"frame {f} ({row['time_ps']:.0f} ps): coulomb {row['coulomb']:.2f}, lj {row['lj']:.2f}, "
                f"induction {row['induction']:.2f} kJ/mol, {row['seconds']:.1f} s")  # fmt: skip
    n_mol = len(_molecule_slices(top))
    return {"n_molecules": n_mol, "polarizable": top.drude is not None, "cutoff_nm": cutoff_nm,
            "ewald_tolerance": ewald_tolerance, "tail": tail, "scf_tolerance": scf_tolerance,
            "scf_platform": scf_platform, "box": box,
            "per_molecule_kJ_mol": per_molecule(rows, n_mol), "frames": rows}  # fmt: skip


# --- gas phase ---------------------------------------------------------------------------------------------------

MINIMIZER_TOLERANCE = 1e-3  # kJ mol⁻¹ nm⁻¹ (OpenMM's RMS force criterion; numerical setting)


def gas_phase(top: oracle.Topology, positions_nm: np.ndarray, *, minimize: bool = False,
              extra_forces: Sequence[mm.Force] = (), scf_tolerance: float = SCF_TOLERANCE,
              minimizer_tolerance: float = MINIMIZER_TOLERANCE) -> dict:  # fmt: skip
    """One molecule without a box: terms at `positions_nm` (atoms) and, with `minimize`, at the local minimum.

    Returns {"single_point": {...}, "minimized": {...}} with the terms of the permanent model, for a Drude package the
    SCF terms and `induction`, the energy `E` (SCF total, or permanent total), and for the minimum the positions.
    """
    if top.cell_nm is not None:
        raise ValueError("gas_phase needs a package without a box (fixed_structure.single_molecule)")
    ev = Evaluator.make(top, extra_forces=extra_forces)
    x = np.asarray(positions_nm, dtype=float)
    out = {"single_point": _gas_record(ev.evaluate(x, scf_tolerance=scf_tolerance))}
    if minimize:
        context = ev.pol if ev.pol is not None else ev.perm
        context.setPositions(oracle.extended_positions(top, x))
        mm.LocalEnergyMinimizer.minimize(context, minimizer_tolerance, 0)
        xm = np.asarray(context.getState(getPositions=True).getPositions(asNumpy=True).value_in_unit(unit.nanometer))
        d0 = xm[top.n_atoms:] - xm[top.drude.atom] if top.drude is not None else None
        rec = _gas_record(ev.evaluate(xm[: top.n_atoms], scf_tolerance=scf_tolerance, displacement_nm=d0))
        rec["positions_nm"] = xm[: top.n_atoms].tolist()
        out["minimized"] = rec
    return out


def _gas_record(r: dict) -> dict:
    rec = {"permanent": r["permanent"], "induction": r["induction"]}
    if "scf" in r:
        rec["scf"] = r["scf"]
        rec["scf_iterations"] = r["scf_iterations"]
        rec["E"] = r["scf"]["total"]
    else:
        rec["E"] = r["permanent"]["total"]
    return rec


# --- command line ------------------------------------------------------------------------------------------------


def _jsonable(obj):
    if isinstance(obj, dict):
        return {k: _jsonable(v) for k, v in obj.items() if k != "displacement_nm"}
    if isinstance(obj, list):
        return [_jsonable(v) for v in obj]
    if isinstance(obj, np.generic):
        return obj.item()
    return obj


def main(argv: Sequence[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    t = sub.add_parser("terms", help="intermolecular terms per molecule on liquid frames")
    t.add_argument("package", type=Path)
    t.add_argument("frames", type=Path)
    t.add_argument("--composition", type=Path, help="the package the frames belong to (for a variant model)")
    t.add_argument("--cutoff-nm", type=float, default=1.4)
    t.add_argument("--ewald-tolerance", type=float, default=1e-5)
    t.add_argument("--no-tail", action="store_true")
    t.add_argument("--frames", dest="select", help="comma-separated frame indices (default: all)")
    t.add_argument("--scf-tolerance", type=float, default=SCF_TOLERANCE)
    t.add_argument("--scf-platform", choices=("Reference", "CPU"), default="Reference",
                   help="CPU: relax on OpenMM's CPU platform first, then confirm on Reference (energies: Reference)")
    t.add_argument("--box", choices=("frames", "package"), default="frames",
                   help="package: constant-volume frames in the package's cell (checked to 1e-5 nm)")
    t.add_argument("--out", type=Path, required=True)
    g = sub.add_parser("gas", help="one molecule in the gas phase: single point, optionally minimized")
    g.add_argument("package", type=Path)
    g.add_argument("--molecule-type")
    g.add_argument("--positions", type=Path, help="NPY (n, 3) nm; default: the package's first molecule")
    g.add_argument("--minimize", action="store_true")
    g.add_argument("--out", type=Path, required=True)
    a = ap.parse_args(argv)
    if a.cmd == "terms":
        model = read_document(a.package)
        ref = read_document(a.composition) if a.composition else None
        frames = dict(np.load(a.frames))
        select = None if a.select is None else [int(s) for s in a.select.split(",")]
        res = liquid_terms(model, frames, reference_doc=ref, cutoff_nm=a.cutoff_nm, ewald_tolerance=a.ewald_tolerance,
                           tail=not a.no_tail, select=select, scf_tolerance=a.scf_tolerance,
                           scf_platform=a.scf_platform, box=a.box, log=lambda s: print(s, flush=True))  # fmt: skip
        res["package"] = str(a.package)
        res["composition"] = None if a.composition is None else str(a.composition)
        res["frames_file"] = str(a.frames)
    else:
        doc = read_document(a.package)
        top = single_molecule(doc, a.molecule_type)
        if a.positions is not None:
            x = np.load(a.positions)
        else:
            x = np.load(a.package / "positions.npy")[: top.n_atoms]
        res = gas_phase(top, x, minimize=a.minimize)
        res["package"] = str(a.package)
    res["openmm"] = mm.__version__
    a.out.write_text(json.dumps(_jsonable(res), indent=1) + "\n")
    print(json.dumps(_jsonable(res.get("per_molecule_kJ_mol", {k: v.get("E") for k, v in res.items()
                                                                 if isinstance(v, dict)}))))  # fmt: skip
    return 0


if __name__ == "__main__":
    sys.exit(main())
