"""Relaxed QM torsion scans of EMC and DMC for R1-t and the diagnostic M1-t.

Design: docs/design/R1-t-torsions.md §2. Scan definitions, levels, grid and check thresholds:
tools/qm/torsion_scans.toml (proposed, pending the author).

Runs in the Psi4 image with simple-dftd3 (tools/qm/Dockerfile.d3), through run_psi4.sh:

    UCMD_PSI4_IMAGE=ucmd-psi4:1.9.1-d3 bash tools/qm/run_psi4.sh tools/qm/torsion_scan.py \
        run --scan DMC-phi --out tools/qm/results/torsion_scan_DMC-phi.json [--no-energy]

On the host (NumPy only, no Psi4):

    python tools/qm/torsion_scan.py plan --scan EMC-chi          # the steps a run would take
    python tools/qm/torsion_scan.py report FILE.json [...]       # profile, hysteresis, end points

A scan holds one heavy-atom dihedral with optking's `frozen_dihedral` and optimizes everything else at
the geometry level (r1_minima's B3LYP5-D3(BJ)/def2-SVP), then takes a single point at the energy level
(r1_minima's M06-2X/aug-cc-pVTZ, (99, 590) grid, SCF_TIGHT). The background is a conformer of
tools/qm/results/r1_minima_<species>.json. The primary chains start at the grid point nearest the
background's own value and go outwards, each point from the previous optimized geometry turned with
`set_dihedral`. With `hysteresis`, every point is visited again from the other side (check chains).

The result JSON is saved after every optimization and every single point; a rerun resumes and refuses
a file whose scan definition differs. Level overrides mark the file `smoke`.

Validation and parameter input only (ADR 0027 a)); no component imports this code.
"""

from __future__ import annotations

import argparse
import hashlib
import itertools
import json
import os
import platform
import sys
import tempfile
import time
import tomllib
from collections.abc import Callable, Sequence
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Protocol

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import pol_r1_common as c

CONFIG = HERE / "torsion_scans.toml"
RESULTS = HERE / "results"
PRIMARY, CHECK_DOWN, CHECK_UP = "primary", "check-down", "check-up"
PASSES = (PRIMARY, CHECK_DOWN, CHECK_UP)


# --- definitions ---------------------------------------------------------------------------------
@dataclass(frozen=True)
class Checks:
    hysteresis_kjmol: float
    lost_deg: float
    frozen_tolerance_deg: float
    endpoint_match_deg: float
    endpoint_band_kjmol: float
    mirror_tolerance_deg: float


@dataclass(frozen=True)
class ScanDef:
    name: str
    species: str
    atoms: tuple[str, str, str, str]
    background: str
    grid: tuple[float, ...]
    fitted: bool
    hysteresis: bool
    geom_level: str
    energy_level: str


def make_grid(start_deg: float, stop_deg: float, step_deg: float) -> tuple[float, ...]:
    """Grid values from start to stop inclusive. The step must divide the range, the range must lie in
    [−180, 180] and span less than a full turn (−180 and 180 are the same dihedral)."""
    if step_deg <= 0 or stop_deg <= start_deg:
        raise ValueError(
            f"grid {start_deg}..{stop_deg} by {step_deg}: needs stop > start, step > 0"
        )
    if start_deg < -180.0 or stop_deg > 180.0 or stop_deg - start_deg >= 360.0:
        raise ValueError(
            f"grid {start_deg}..{stop_deg}: must lie in [-180, 180], less than 360 wide"
        )
    n = (stop_deg - start_deg) / step_deg
    if abs(n - round(n)) > 1e-9:
        raise ValueError(f"grid step {step_deg} does not divide {start_deg}..{stop_deg}")
    return tuple(round(start_deg + k * step_deg, 9) for k in range(round(n) + 1))


def load_config(path: Path = CONFIG) -> tuple[dict, dict[str, ScanDef], Checks]:
    cfg = tomllib.loads(path.read_text(encoding="utf-8"))
    g = cfg["grid"]
    scans = {}
    for s in cfg["scan"]:
        sg = s.get("grid", g)
        grid = make_grid(sg["start_deg"], sg["stop_deg"], sg["step_deg"])
        if len(s["atoms"]) != 4:
            raise ValueError(f"{s['name']}: a dihedral needs 4 atoms")
        scans[s["name"]] = ScanDef(s["name"], s["species"], tuple(s["atoms"]), s["background"], grid,
                                   bool(s["fitted"]), bool(s["hysteresis"]),
                                   cfg["levels"]["geometry"], cfg["levels"]["energy"])  # fmt: skip
    return cfg, scans, Checks(**cfg["checks"])


def point_key(deg: float) -> str:
    """Stable JSON key of a grid value, e.g. "+015.0", "-165.0"."""
    return f"{deg:+06.1f}"


def angle_change(a: float, b: float) -> float:
    """Smallest absolute difference of two angles (degrees)."""
    return abs((a - b + 180.0) % 360.0 - 180.0)


# --- molecule ------------------------------------------------------------------------------------
@dataclass(frozen=True)
class Background:
    species: str
    conformer: str
    names: list[str]
    elements: list[str]
    bonds: list[list[int]]
    charge: int
    xyz_angstrom: np.ndarray
    source: str
    sha256: str
    minima: dict  # the whole r1_minima document (for references and end points)


def load_background(species: str, conformer: str, results: Path = RESULTS) -> Background:
    path = results / f"r1_minima_{species}.json"
    raw = path.read_bytes()
    doc = json.loads(raw)
    if conformer not in doc["unique"]:
        raise ValueError(
            f"{species}: {conformer!r} is not a unique minimum of {path.name}: {doc['unique']}"
        )
    xyz = np.array(doc["conformers"][conformer]["opt"]["xyz_angstrom"], float)
    return Background(species, conformer, doc["names"], doc["elements"], doc["bonds"], doc["charge"], xyz,
                      f"tools/qm/results/{path.name}", hashlib.sha256(raw).hexdigest(), doc)  # fmt: skip


def resolve(names: Sequence[str], bonds, atoms: Sequence[str]) -> tuple[int, int, int, int]:
    """Atom indices of a dihedral given by names; the four atoms must form a bonded chain."""
    missing = [a for a in atoms if a not in names]
    if missing:
        raise ValueError(f"unknown atoms {missing}")
    q = tuple(names.index(a) for a in atoms)
    nb = c.neighbours(len(names), bonds)
    for a, b in itertools.pairwise(q):
        if b not in nb[a]:
            raise ValueError(f"{atoms}: {names[a]} and {names[b]} are not bonded")
    return q  # type: ignore[return-value]


def heavy_torsions(elements: Sequence[str], bonds) -> list[tuple[int, int, int, int]]:
    """Every proper dihedral i-j-k-l with four heavy atoms (j < k), as conformers.py enumerates them."""
    heavy = {i for i, e in enumerate(elements) if e != "H"}
    nb = c.neighbours(len(elements), bonds)
    out = []
    for j in sorted(heavy):
        for k in sorted(x for x in nb[j] if x in heavy and x > j):
            for i in sorted(x for x in nb[j] if x in heavy and x != k):
                for m in sorted(x for x in nb[k] if x in heavy and x != j):
                    if i != m:
                        out.append((i, j, k, m))
    return out


def equivalent_dihedrals(elements, bonds, quad) -> list[tuple[int, int, int, int]]:
    """The other carbonate dihedrals (pol_r1_common.carbonate_dihedrals) that are topologically
    equivalent to `quad`: DMC's second O=C-O-C, none for EMC's."""
    cls = c.topological_classes(elements, bonds)
    sig = tuple(cls[i] for i in quad)
    out = []
    for d in c.carbonate_dihedrals(elements, bonds):
        if set(d) == set(quad):
            continue
        s = tuple(cls[i] for i in d)
        if s in (sig, sig[::-1]):
            out.append(tuple(d))
    return out


def mirror_info(elements, bonds, xyz, quad, tol_deg: float) -> dict:
    """Whether −φ is the mirror image of φ: every heavy-atom dihedral on another bond than the
    scanned one is planar (within tol of 0 or 180) in the background."""
    j, k = sorted(quad[1:3])
    others = {}
    for t in heavy_torsions(elements, bonds):
        if tuple(sorted(t[1:3])) == (j, k):
            continue
        others["-".join(map(str, t))] = round(c.dihedral(xyz, *t), 3)
    ok = all(min(angle_change(v, 0.0), angle_change(v, 180.0)) <= tol_deg for v in others.values())
    return {"ok": ok, "tolerance_deg": tol_deg, "other_heavy_dihedrals_deg": others}


# --- plan ----------------------------------------------------------------------------------------
@dataclass(frozen=True)
class Step:
    pass_: str
    target_deg: float
    source: tuple[str, float] | None  # (pass, grid value) of the start geometry; None = background


def plan(grid: Sequence[float], phi0_deg: float, hysteresis: bool) -> list[Step]:
    """Primary chains outwards from the grid point nearest phi0 (up, then down), then, with
    `hysteresis`, check chains that visit every point from the other side: from the upper end down
    and from the lower end up, each to the start point, starting from the primary end geometry."""
    g = list(grid)
    i0 = int(np.argmin([angle_change(x, phi0_deg) for x in g]))
    steps = [Step(PRIMARY, g[i0], None)]
    steps += [Step(PRIMARY, g[i], (PRIMARY, g[i - 1])) for i in range(i0 + 1, len(g))]
    steps += [Step(PRIMARY, g[i], (PRIMARY, g[i + 1])) for i in range(i0 - 1, -1, -1)]
    if hysteresis:
        top, bottom = len(g) - 1, 0
        for i in range(top - 1, i0 - 1, -1):
            src = (PRIMARY, g[top]) if i == top - 1 else (CHECK_DOWN, g[i + 1])
            steps.append(Step(CHECK_DOWN, g[i], src))
        for i in range(bottom + 1, i0 + 1):
            src = (PRIMARY, g[bottom]) if i == bottom + 1 else (CHECK_UP, g[i - 1])
            steps.append(Step(CHECK_UP, g[i], src))
    return steps


# --- backends ------------------------------------------------------------------------------------
class Backend(Protocol):
    geom_level: str
    energy_level: str

    def optimize(self, elements, xyz, charge: int, frozen: tuple[int, int, int, int]) -> dict: ...

    def energy(self, elements, xyz, charge: int) -> dict: ...


def split_level(level: str) -> tuple[str, str]:
    method, basis = level.lower().split("/")
    return method, basis


class Psi4Backend:
    """Constrained optimization and single point with the settings of pol_r1_monomer.py (imported
    inside the image only): the same `molecule`, SCF settings, D3(BJ) functional and DFT grid."""

    def __init__(self, geom_level: str, energy_level: str) -> None:
        import pol_r1_monomer as m  # imports psi4: inside the image only

        self.m = m
        self.psi4 = m.psi4
        self.geom_level, self.energy_level = geom_level, energy_level

    def optimize(self, elements, xyz, charge, frozen) -> dict:
        psi4, m = self.psi4, self.m
        method, basis = split_level(self.geom_level)
        t0 = time.time()
        # as pol_r1_monomer.optimize, plus the frozen dihedral (optking counts atoms from 1)
        m.set_opts({"basis": basis, "geom_maxiter": 200, "d_convergence": 1e-8,
                    "frozen_dihedral": " ".join(str(i + 1) for i in frozen)})  # fmt: skip
        mol = m.molecule(elements, xyz, charge, name="scan")
        if method == "b3lyp5-d3bj":
            e = psi4.optimize("scf", dft_functional=m.b3lyp5_d3bj(), molecule=mol)
        else:
            e = psi4.optimize(method, molecule=mol)
        psi4.core.clean()
        m.set_opts({})
        return {"level": self.geom_level, "energy_hartree": float(e),
                "xyz_angstrom": m.xyz_of(mol).round(8).tolist(), "wall_s": round(time.time() - t0, 1)}  # fmt: skip

    def energy(self, elements, xyz, charge) -> dict:
        psi4, m = self.psi4, self.m
        method, basis = split_level(self.energy_level)
        t0 = time.time()
        # as the zero-field step of pol_r1_monomer.descriptors: centre of mass at the origin, grid
        x = m.com_shifted(elements, xyz, charge)
        ref = "rhf" if method == "hf" else "rks"
        m.set_opts({"basis": basis, "reference": ref} | m.GRID)
        mol = m.molecule(elements, x, charge, name="sp")
        e = psi4.energy(method, molecule=mol)
        psi4.core.clean()
        m.set_opts({})
        return {"level": self.energy_level, "grid": [m.GRID["dft_radial_points"], m.GRID["dft_spherical_points"]],
                "energy_hartree": float(e), "wall_s": round(time.time() - t0, 1)}  # fmt: skip


# --- driver --------------------------------------------------------------------------------------
def definition(defn: ScanDef, bg: Background) -> dict:
    """What a stored scan must match to be resumed."""
    d = asdict(defn)
    d["atoms"], d["grid"] = list(defn.atoms), list(defn.grid)
    d["background"] = {"conformer": bg.conformer, "source": bg.source, "sha256": bg.sha256}
    return d


def run_scan(defn: ScanDef, bg: Background, backend: Backend, res: dict, save: Callable[[], None],
             checks: Checks, energy: bool = True, max_steps: int | None = None,
             log: Callable[..., None] = print) -> int:  # fmt: skip
    """Run (or resume) the scan into `res`. Returns the number of new optimizations."""
    quad = resolve(bg.names, bg.bonds, defn.atoms)
    want = definition(defn, bg)
    if "scan" in res and res["scan"] != want:
        raise ValueError(f"{defn.name}: the stored scan definition differs; use a new output file.\n"
                         f"stored: {res['scan']}\nnow:    {want}")  # fmt: skip
    res["scan"] = want
    res.setdefault("tool", "tools/qm/torsion_scan.py")
    res.setdefault("design", "docs/design/R1-t-torsions.md")
    res.setdefault("species", bg.species)
    res.setdefault("names", bg.names)
    res.setdefault("elements", bg.elements)
    res.setdefault("bonds", bg.bonds)
    res["indices"] = list(quad)
    phi0 = c.dihedral(bg.xyz_angstrom, *quad)
    res["background_dihedral_deg"] = round(phi0, 4)
    res["mirror"] = mirror_info(
        bg.elements, bg.bonds, bg.xyz_angstrom, quad, checks.mirror_tolerance_deg
    )
    res["equivalent"] = [
        [bg.names[i] for i in d] for d in equivalent_dihedrals(bg.elements, bg.bonds, quad)
    ]
    pts = res.setdefault("points", {})
    for p in PASSES:
        pts.setdefault(p, {})
    save()
    new = 0
    for n, st in enumerate(plan(defn.grid, phi0, defn.hysteresis)):
        if max_steps is not None and n >= max_steps:
            break
        key = point_key(st.target_deg)
        rec = pts[st.pass_].get(key)
        if rec is None:
            if st.source is None:
                start, origin = bg.xyz_angstrom, f"background {bg.conformer}"
            else:
                src = pts[st.source[0]][point_key(st.source[1])]
                start, origin = (
                    np.array(src["opt"]["xyz_angstrom"]),
                    f"{st.source[0]} {point_key(st.source[1])}",
                )
            x0 = c.set_dihedral(start, bg.bonds, *quad, st.target_deg)
            opt = backend.optimize(bg.elements, x0, bg.charge, quad)
            final = c.dihedral(np.array(opt["xyz_angstrom"]), *quad)
            opt["dihedral_deg"] = round(final, 6)
            if angle_change(final, st.target_deg) > checks.frozen_tolerance_deg:
                res.setdefault("rejected", []).append({"pass": st.pass_, "key": key, "opt": opt})
                save()
                raise RuntimeError(
                    f"{defn.name} {st.pass_} {key}: the frozen dihedral ended at {final:.4f} deg"
                )
            rec = pts[st.pass_][key] = {"phi_deg": st.target_deg, "start_from": origin, "opt": opt}
            new += 1
            save()
            log(
                defn.name,
                st.pass_,
                key,
                "opt",
                opt["energy_hartree"],
                opt["wall_s"],
                "s",
                flush=True,
            )
        if energy and st.pass_ == PRIMARY and "energy" not in rec:
            rec["energy"] = backend.energy(bg.elements, rec["opt"]["xyz_angstrom"], bg.charge)
            save()
            log(defn.name, st.pass_, key, "energy", rec["energy"]["energy_hartree"], rec["energy"]["wall_s"], "s",
                flush=True)  # fmt: skip
    return new


# --- report --------------------------------------------------------------------------------------
def _ref_energies(res: dict) -> dict[str, float | None]:
    """Reference energies (hartree) of the r1_minima lowest conformer, per level, if the scan's levels
    are r1_minima's; else None (relative to the scan's own lowest point)."""
    doc = json.loads((RESULTS / f"r1_minima_{res['species']}.json").read_text())
    low = doc["conformers"][doc["lowest"]]
    out: dict[str, float | None] = {"geom": None, "energy": None}
    if res["scan"]["geom_level"] == low["opt"]["level"]:
        out["geom"] = low["opt"]["energy_hartree"]
    if res["scan"]["energy_level"] == low["desc"]["level"]:
        out["energy"] = low["desc"]["energy_hartree"]
    return out


def profile(res: dict) -> list[dict]:
    """Primary points in grid order with relative energies (kJ/mol) at both levels."""
    ref = _ref_energies(res)
    rows = sorted(res["points"][PRIMARY].values(), key=lambda r: r["phi_deg"])
    eg = [r["opt"]["energy_hartree"] for r in rows]
    ee = [r["energy"]["energy_hartree"] for r in rows if "energy" in r]
    rg = ref["geom"] if ref["geom"] is not None else min(eg, default=0.0)
    re_ = ref["energy"] if ref["energy"] is not None else min(ee, default=0.0)
    out = []
    for r in rows:
        row = {
            "phi_deg": r["phi_deg"],
            "rel_geom_kjmol": (r["opt"]["energy_hartree"] - rg) * c.KJMOL_PER_HARTREE,
        }
        if "energy" in r:
            row["rel_energy_kjmol"] = (r["energy"]["energy_hartree"] - re_) * c.KJMOL_PER_HARTREE
        out.append(row)
    return out


def hysteresis(res: dict, checks: Checks) -> list[dict]:
    """Check chains against the primary chain at the geometry level: ΔE (kJ/mol) and the largest
    change of any heavy-atom dihedral; flagged above the configured thresholds."""
    tors = heavy_torsions(res["elements"], res["bonds"])
    out = []
    for p in (CHECK_DOWN, CHECK_UP):
        for key, r in sorted(res["points"][p].items(), key=lambda kv: kv[1]["phi_deg"]):
            prim = res["points"][PRIMARY].get(key)
            if prim is None:
                continue
            de = (r["opt"]["energy_hartree"] - prim["opt"]["energy_hartree"]) * c.KJMOL_PER_HARTREE
            xa, xb = np.array(r["opt"]["xyz_angstrom"]), np.array(prim["opt"]["xyz_angstrom"])
            dmax = max(angle_change(c.dihedral(xa, *t), c.dihedral(xb, *t)) for t in tors)
            flag = abs(de) > checks.hysteresis_kjmol or dmax > checks.lost_deg
            out.append({"pass": p, "phi_deg": r["phi_deg"], "delta_kjmol": de, "max_dihedral_change_deg": dmax,
                        "flag": flag})  # fmt: skip
    return out


def endpoints(res: dict, checks: Checks) -> list[dict]:
    """Primary points whose heavy-atom dihedrals all lie within `endpoint_match_deg` of an r1_minima
    conformer: their gap to the lowest conformer against r1_minima's, per level."""
    doc = json.loads((RESULTS / f"r1_minima_{res['species']}.json").read_text())
    tors = heavy_torsions(res["elements"], res["bonds"])
    low = doc["conformers"][doc["lowest"]]
    ref = _ref_energies(res)
    out = []
    for key, r in sorted(res["points"][PRIMARY].items(), key=lambda kv: kv[1]["phi_deg"]):
        x = np.array(r["opt"]["xyz_angstrom"])
        for name in doc["unique"]:
            cf = doc["conformers"][name]
            y = np.array(cf["opt"]["xyz_angstrom"])
            dev = max(angle_change(c.dihedral(x, *t), c.dihedral(y, *t)) for t in tors)
            if dev > checks.endpoint_match_deg:
                continue
            row = {"phi_deg": r["phi_deg"], "conformer": name, "max_dihedral_deviation_deg": dev}
            for lvl, e_scan, e_min, e_low in (
                ("geom", r["opt"]["energy_hartree"], cf["opt"]["energy_hartree"], low["opt"]["energy_hartree"]),
                ("energy", r.get("energy", {}).get("energy_hartree"), cf["desc"]["energy_hartree"],
                 low["desc"]["energy_hartree"]),
            ):  # fmt: skip
                if e_scan is None or ref[lvl] is None:
                    continue
                gap_scan = (e_scan - ref[lvl]) * c.KJMOL_PER_HARTREE
                gap_min = (e_min - e_low) * c.KJMOL_PER_HARTREE
                row[f"{lvl}_gap_scan_kjmol"] = gap_scan
                row[f"{lvl}_gap_r1_minima_kjmol"] = gap_min
                row[f"{lvl}_pass"] = abs(gap_scan - gap_min) <= checks.endpoint_band_kjmol
            out.append(row)
    return out


def report(res: dict, checks: Checks) -> dict:
    return {"scan": res["scan"]["name"], "smoke": bool(res.get("smoke")), "mirror_ok": res["mirror"]["ok"],
            "profile": profile(res), "hysteresis": hysteresis(res, checks), "endpoints": endpoints(res, checks)}  # fmt: skip


def print_report(rep: dict) -> None:
    print(
        f"## {rep['scan']}{'  (smoke)' if rep['smoke'] else ''}; mirror symmetric: {rep['mirror_ok']}"
    )
    print("phi_deg  rel_geom_kJ/mol  rel_energy_kJ/mol")
    for r in rep["profile"]:
        e = r.get("rel_energy_kjmol")
        print(
            f"{r['phi_deg']:7.1f}  {r['rel_geom_kjmol']:15.3f}  {'' if e is None else f'{e:17.3f}'}"
        )
    for h in rep["hysteresis"]:
        print(f"hysteresis {h['pass']} {h['phi_deg']:7.1f}: dE {h['delta_kjmol']:+.3f} kJ/mol, "
              f"max dihedral change {h['max_dihedral_change_deg']:.1f} deg{'  FLAG' if h['flag'] else ''}")  # fmt: skip
    for e in rep["endpoints"]:
        parts = [f"{lvl}: scan {e[f'{lvl}_gap_scan_kjmol']:.2f} vs r1_minima {e[f'{lvl}_gap_r1_minima_kjmol']:.2f}"
                 f" ({'pass' if e[f'{lvl}_pass'] else 'MISS'})" for lvl in ("geom", "energy")
                 if f"{lvl}_pass" in e]  # fmt: skip
        text = "; ".join(parts) or "no gap (the scan's levels are not r1_minima's)"
        print(f"end point {e['phi_deg']:7.1f} = {e['conformer']}: {text}")


# --- CLI -----------------------------------------------------------------------------------------
def provenance(argv: Sequence[str], threads: int, psi4_version: str | None) -> dict:
    return {"psi4": psi4_version, "image": os.environ.get("UCMD_PSI4_IMAGE"),
            "image_id": os.environ.get("UCMD_PSI4_IMAGE_ID"), "git_head": os.environ.get("UCMD_GIT_HEAD"),
            "git_dirty": os.environ.get("UCMD_GIT_DIRTY"), "threads": threads, "host": platform.node(),
            "argv": list(argv), "started": time.strftime("%Y-%m-%dT%H:%M:%S%z")}  # fmt: skip


def cmd_run(a, cfg, scans, checks) -> int:
    defn = scans[a.scan]
    smoke = bool(a.geom_level or a.energy_level)
    if smoke:
        defn = ScanDef(**{**asdict(defn), "geom_level": a.geom_level or defn.geom_level,
                          "energy_level": a.energy_level or defn.energy_level})  # fmt: skip
    bg = load_background(defn.species, defn.background)
    out = a.out.resolve()
    log_dir = a.log_dir.resolve()
    log_dir.mkdir(parents=True, exist_ok=True)
    workdir = Path(tempfile.mkdtemp(prefix=f"{out.stem}_", dir=log_dir))
    import psi4

    os.chdir(workdir)  # Psi4's scratch and optking's files stay out of the repository
    psi4.set_num_threads(a.threads)
    psi4.set_memory(a.memory)
    psi4.core.set_output_file(str(log_dir / f"{out.stem}.out"), True)
    res = json.loads(out.read_text()) if out.exists() else {}
    res.setdefault("config", {"status": cfg["status"], "checks": asdict(checks)})
    res.setdefault("runs", []).append(provenance(sys.argv[1:], a.threads, psi4.__version__))
    if smoke:
        res["smoke"] = True

    def save() -> None:
        out.write_text(json.dumps(res, indent=1, ensure_ascii=False) + "\n")

    t0 = time.time()
    backend = Psi4Backend(defn.geom_level, defn.energy_level)
    new = run_scan(
        defn, bg, backend, res, save, checks, energy=not a.no_energy, max_steps=a.max_steps
    )
    res["runs"][-1]["wall_s"] = round(time.time() - t0, 1)
    res["runs"][-1]["new_optimizations"] = new
    save()
    return 0


def main(argv: Sequence[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--config", type=Path, default=CONFIG)
    sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("run", help="run or resume one scan (Psi4 image)")
    r.add_argument("--scan", required=True)
    r.add_argument("--out", type=Path, required=True)
    r.add_argument(
        "--no-energy", action="store_true", help="geometry level only (proposal E, step 1)"
    )
    r.add_argument("--max-steps", type=int, help="stop after this many plan steps (smoke tests)")
    r.add_argument("--geom-level", help="override, e.g. hf/sto-3g (smoke tests only)")
    r.add_argument("--energy-level", help="override, e.g. hf/sto-3g (smoke tests only)")
    r.add_argument("--threads", type=int, default=12)
    r.add_argument("--memory", default="16 GB")
    r.add_argument("--log-dir", type=Path, default=Path("tools/qm/out"))
    p = sub.add_parser("plan", help="print the steps of a scan (host)")
    p.add_argument("--scan", required=True)
    q = sub.add_parser("report", help="profile, hysteresis and end points of scan files (host)")
    q.add_argument("files", nargs="+", type=Path)
    q.add_argument("--json", type=Path, help="also write the reports as JSON")
    a = ap.parse_args(argv)
    cfg, scans, checks = load_config(a.config)
    if a.cmd == "run":
        return cmd_run(a, cfg, scans, checks)
    if a.cmd == "plan":
        d = scans[a.scan]
        bg = load_background(d.species, d.background)
        quad = resolve(bg.names, bg.bonds, d.atoms)
        phi0 = c.dihedral(bg.xyz_angstrom, *quad)
        print(
            f"{d.name}: {'-'.join(d.atoms)} on {d.species} {d.background} (phi0 = {phi0:.2f} deg)"
        )
        print("mirror:", json.dumps(mirror_info(bg.elements, bg.bonds, bg.xyz_angstrom, quad,
                                                checks.mirror_tolerance_deg)))  # fmt: skip
        for st in plan(d.grid, phi0, d.hysteresis):
            src = "background" if st.source is None else f"{st.source[0]} {point_key(st.source[1])}"
            print(f"{st.pass_:10s} {point_key(st.target_deg)}  from {src}")
        return 0
    reps = [report(json.loads(f.read_text()), checks) for f in a.files]
    for rep in reps:
        print_report(rep)
    if a.json:
        a.json.write_text(json.dumps(reps, indent=1) + "\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
