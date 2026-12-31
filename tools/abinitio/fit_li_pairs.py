"""Li⁺ pair terms fitted to the QM binding curves (POL-R1 §3.4), for R1 and a fixed-charge control.

    tools/oracle/.venv/bin/python tools/abinitio/fit_li_pairs.py fit --package PKG.ucsys \\
        --curves tools/qm/results/r1_li_scan_{EC,EMC,DMC,VC}.json \\
        --form 12-6 12-6-4 --target i --q-li 1.0 0.75 --out OUT.json

What it fits (design: docs/design/POL-R1-qm-inputs.md §3; proposal D of 2026-12-22, step 0):
- **Curves:** the rigid radial scans of `tools/qm/li_scan.py` (`r1_li_scan_<SP>.json`). The target is
  `mp2cbs-cv` at every point plus δCCSD(T)/aDZ interpolated piecewise-linearly in r and held constant
  beyond the outer δ points (§3.2). Points marked `heldout_delta` do not enter the interpolation
  (`--delta-knots design`); their check (interpolated against computed δ, 0.1 kcal/mol) is reported.
  `--delta-knots all` uses them as knots too (what proposal D's preview did). Points with
  E_QM > +10 kcal/mol are dropped (AI-2 §3).
- **Force-field side:** E_int at the fixed QM geometry, E(complex) − E(Li⁺) − E(partner). The partner
  is rigid, so only Li⁺–partner terms remain: E_FF = E_rest + E_pair(θ), where E_pair is the fitted
  term on the *pair type* (the type of the partner atom nearest to Li⁺ at the QM minimum: the
  carbonyl O of a carbonate, F of PF₆⁻) and E_rest is everything else. E_rest does not depend on θ,
  also with Drude particles (they carry no LJ), so it is computed once per point.
  - `fixed-charge` model: charges and LJ of a system package (e.g. M1); E_rest is Coulomb plus the
    LJ of every other Li⁺ pair (combination rule or the package's own overrides), in closed form.
  - `drude` model (R1): the package's topology and LJ, Dang's Li⁺ LJ, q' and lumped α of a POL-R1
    parameter file, Drude particles relaxed with the cores fixed (tools/ffcheck/li_binding_drude.py,
    OpenMM Reference).
- **Forms** (E_pair, r in nm, energies in kJ/mol; every form is linear in its coefficients):
  - `12-6`: 4ε[(σ/r)¹² − (σ/r)⁶] on the pair type, i.e. A/r¹² − B/r⁶, A = 4εσ¹², B = 4εσ⁶;
  - `12-6-4`: plus −C4/r⁴ on the pair type only;
  - `12-6-4alpha`: the 12-6 on the pair type plus −κ α_j / r_j⁴ on every partner atom j, C4_j = κ α_j
    with the POL-R1 atomic α (α-V, H lumped onto its heavy atom). The form of Li & Merz, J. Chem.
    Theory Comput. 10, 289 (2014), doi 10.1021/ct400751u: C4 scaled by the atomic polarizability.
    Only the form is taken; κ is fitted here;
  - `12-6-4uniform`: the 12-6 on the pair type plus one C4 on every partner atom (proposal D's
    preview, "one C4 on every solvent atom");
  - `12-6-bracket`: the 12-6 fitted, C4_j = ½ k_e q² α_j fixed (no fit): the charge-induced-dipole
    energy of an unscreened point charge q (the form of test_li_binding_drude.py). q is the Li⁺
    charge the fit is evaluated at (q_run for target i, 1 for ii and iii).
- **Targets** (D, Q2; none is a default, the author has not chosen):
  - `i`:   E_FF(q_Li = q_run) against E_QM. At q_run = ζ the short-range term absorbs the scaled
           Coulomb ("a full-charge curve fitted at ζ");
  - `ii`:  E_FF − E_elec at q_run against E_QM − E_elec(full charges): the short-range part is fitted
           at full charge and run at ζ (ECC-like). E_elec is the force field's electrostatic E_int
           (Coulomb, and the Drude terms in the drude model). It does not depend on θ, so (ii) at any
           q_run gives the parameters and residuals of (i) at q = 1. That is by construction;
  - `iii`: ions at ±1 plus C4 (Li & Merz's route): q_run must be 1 and the form must carry C4.
  Ion charges move together: a charged partner (PF₆⁻) scales with Li⁺, so both are ±q_run.
- **Variants** (§3.4): P, one parameter set per curve; S, one set shared by `--shared` (default EC
  EMC DMC), the other curves held out and evaluated with it.
- **Solver:** the objective is the design's, Σ [(E_FF,i − E_QM,i)/b_i]², b_i = max(0.5 kcal/mol,
  0.02 |E_QM,i|). The forms are linear in their coefficients (A, B, C4, κ ≥ 0), so the weighted
  non-negative least squares (Lawson–Hanson, NumPy) gives the global minimum without starting values;
  the design's Levenberg–Marquardt would converge to the same point. Uncertainties come from the
  Jacobian (covariance of the free coefficients, scaled by the reduced χ²) and are propagated to σ, ε.
- **Bands** (§3.5, "proposed, Q6", overridable): L1 E at the QM minimum (offset 0) within b; L2
  weighted RMS ≤ 1 and every point within 2 b; L3 the force-field minimum along the scan line within
  ±0.03 Å of the QM minimum (offset 0); L4 differences between solvents at the minima within 0.5.
- **Refusal:** a C4 term on a pair in which either atom carries a Drude particle counts induction
  twice. The tool refuses it (and target iii) with the drude model.

Writes JSON with provenance (curve and package hashes, form, target, weights, bands, residuals).
Fitted values are scratch: never into a template, a package or git.

`clusters` (D's step 1 / L7, report only): rigid E_int of Li⁺(EC)ₙ(EMC)₄₋ₙ at the QM cluster
geometries with the fitted P parameters, against the ωB97M-V/def2-TZVPD energies at the same
geometries, and the exchange energies ΔE_n = E(n) − E(0).

Validation only, like tools/oracle: nothing in the components imports it.
"""

from __future__ import annotations

import argparse
import contextlib
import dataclasses
import hashlib
import io
import itertools
import json
import math
import subprocess
import sys
from collections.abc import Callable, Sequence
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve()
REPO = HERE.parents[2]
sys.path.insert(0, str(HERE.parents[1] / "ffcheck"))
sys.path.insert(0, str(HERE.parents[1] / "qm"))

from li_binding import COULOMB_KJMOL_NM, KCAL_IN_KJ  # CODATA 2018, defined in one place

NM_PER_ANGSTROM = 0.1  # exact (definition)
ANGSTROM3_IN_NM3 = NM_PER_ANGSTROM**3
BOND_MAX_NM = 0.19  # bond perception in a QM geometry: every bond < 0.19 nm (H–H pairs never bond)
TOOL = "tools/abinitio/fit_li_pairs.py"
FORMAT = "ucmd-li-pair-fit"
FORMAT_VERSION = 1

# --- bands: POL-R1 §3.5, "proposed, Q6" (proposed, pending the author) ---------------------------


@dataclasses.dataclass(frozen=True)
class Bands:
    floor_kcalmol: float = 0.5  # b_i = max(floor, rel |E_QM,i|): gate 2's band
    rel: float = 0.02
    l2_rms: float = 1.0  # weighted RMS of ΔE/b
    l2_max: float = 2.0  # every point within this many b
    l3_angstrom: float = 0.03  # FF minimum against the QM minimum along the scan
    l4_kcalmol: float = 0.5  # differences between solvents at the minima

    def weight(self, e_qm_kcalmol: np.ndarray) -> np.ndarray:
        return np.maximum(self.floor_kcalmol, self.rel * np.abs(e_qm_kcalmol))


# L4 pairs of POL-R1 §3.5 (X − Y); a pair is evaluated when both curves are present
L4_PAIRS = (("EC", "DMC"), ("EC", "EMC"), ("PC", "EC"), ("VC", "EC"))
FORMS = ("12-6", "12-6-4", "12-6-4alpha", "12-6-4uniform", "12-6-bracket")
C4_FORMS = frozenset({"12-6-4", "12-6-4alpha", "12-6-4uniform", "12-6-bracket"})
ALPHA_FORMS = frozenset({"12-6-4alpha", "12-6-bracket"})
E_DROP_KCALMOL = 10.0  # AI-2 §3: points above +10 kcal/mol are dropped
TARGETS = ("i", "ii", "iii")


class Refused(ValueError):
    """A combination the tool will not fit (it would count a term twice or is undefined)."""


# --- QM curves ------------------------------------------------------------------------------------


@dataclasses.dataclass
class Curve:
    """One rigid radial Li⁺ scan. Coordinates in nm, energies in kcal/mol (the QM files' unit)."""

    system: str
    source: str  # repo-relative path or file name
    sha256: str
    elements: list[str]  # partner atoms, QM order
    partner_nm: np.ndarray  # (n, 3), fixed
    anchor: int  # partner index Li⁺ moves away from
    partner_charge: int
    li_nm: np.ndarray  # (m, 3), Li⁺ per point
    offsets_angstrom: np.ndarray
    r_angstrom: np.ndarray
    e_mp2cbs_kcalmol: np.ndarray
    delta_kcalmol: np.ndarray  # interpolated δ at every point
    delta_knots: list[tuple[float, float]]  # (r Å, δ) used for the interpolation
    heldout_delta: list[dict]
    i0: int  # index of the QM minimum (offset 0)
    dropped_offsets_angstrom: list[float] = dataclasses.field(default_factory=list)

    @property
    def e_qm_kcalmol(self) -> np.ndarray:
        return self.e_mp2cbs_kcalmol + self.delta_kcalmol

    @property
    def direction(self) -> np.ndarray:
        u = self.li_nm[self.i0] - self.partner_nm[self.anchor]
        return u / np.linalg.norm(u)

    def li_at(self, r_angstrom: np.ndarray) -> np.ndarray:
        """Li⁺ positions (nm) on the scan line at distances r (Å) from the anchor."""
        r = np.atleast_1d(np.asarray(r_angstrom, float)) * NM_PER_ANGSTROM
        return self.partner_nm[self.anchor] + r[:, None] * self.direction[None, :]


def parse_fragments(text: str) -> list[tuple[list[str], np.ndarray]]:
    """Psi4 geometry string with '--' between fragments → [(elements, xyz Å)] per fragment."""
    out = []
    for block in text.split("--"):
        el, xyz = [], []
        for line in block.splitlines():
            tok = line.split()
            if len(tok) == 4 and tok[0][0].isalpha():
                el.append(tok[0].capitalize())
                xyz.append([float(v) for v in tok[1:]])
        out.append((el, np.array(xyz, float)))
    return out


def sha256(path: Path) -> str:
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def repo_rel(path: Path) -> str:
    """Repo-relative POSIX path, else the file name: outputs never hold this machine's paths."""
    try:
        return Path(path).resolve().relative_to(REPO).as_posix()
    except ValueError:
        return Path(path).name


def load_curve(path: Path, *, orientation: str = "radial", delta_knots: str = "design") -> Curve:
    doc = json.loads(Path(path).read_text(encoding="utf-8"))
    pts = sorted((p for p in doc["points"] if p["orientation"] == orientation),
                 key=lambda p: p["offset_angstrom"])  # fmt: skip
    if not pts:
        raise ValueError(f"{path}: no {orientation} points")
    li, partner, elements = [], None, None
    for p in pts:
        (li_el, li_xyz), (el, xyz) = parse_fragments(p["geometry"])
        if li_el != ["Li"]:
            raise ValueError(f"{path} {p['key']}: the first fragment must be one Li")
        if partner is None:
            partner, elements = xyz, el
        elif el != elements or np.abs(xyz - partner).max() > 1e-6:
            raise ValueError(f"{path} {p['key']}: the partner is not rigid along the scan")
        li.append(li_xyz[0])
    li_nm = np.array(li) * NM_PER_ANGSTROM
    partner_nm = partner * NM_PER_ANGSTROM
    label = doc["anchor"]  # element + 1-based index in the partner fragment, e.g. "O2"
    anchor = int(label[len(label.rstrip("0123456789")) :]) - 1
    if elements[anchor] != label.rstrip("0123456789"):
        raise ValueError(f"{path}: anchor {label} is not a {label.rstrip('0123456789')}")
    offsets = np.array([p["offset_angstrom"] for p in pts], float)
    r = np.array([p["r_angstrom"] for p in pts], float)
    dist = np.linalg.norm(li_nm - partner_nm[anchor], axis=1) / NM_PER_ANGSTROM
    if np.abs(dist - r).max() > 1e-4:
        raise ValueError(f"{path}: r_angstrom is not the Li–anchor distance")
    zero = np.flatnonzero(np.abs(offsets) < 1e-12)
    if len(zero) != 1:
        raise ValueError(f"{path}: needs exactly one point at offset 0 (the QM minimum)")
    i0 = int(zero[0])
    u = (li_nm[i0] - partner_nm[anchor]) / np.linalg.norm(li_nm[i0] - partner_nm[anchor])
    on_line = partner_nm[anchor] + (r * NM_PER_ANGSTROM)[:, None] * u
    if np.abs(on_line - li_nm).max() > 1e-6:
        raise ValueError(f"{path}: the points do not lie on one line from the anchor")
    e_mp2 = np.array([p["levels"]["mp2cbs-cv"]["mp2cbs_kcalmol"] for p in pts], float)
    knots, heldout = [], []
    for p, ri in zip(pts, r, strict=True):
        d = p["levels"].get("delta")
        if d is None:
            continue
        val = float(d["parts_kcalmol"]["delta_ccsdt_aug-cc-pvdz"])
        if p.get("heldout_delta") and delta_knots == "design":
            heldout.append({"offset_angstrom": p["offset_angstrom"], "r_angstrom": float(ri),
                            "delta_kcalmol": val})  # fmt: skip
        else:
            knots.append((float(ri), val))
    if not knots:
        raise ValueError(f"{path}: no δCCSD(T) points")
    kr, kv = np.array([k[0] for k in knots]), np.array([k[1] for k in knots])
    delta = np.interp(r, kr, kv)  # piecewise linear, constant beyond the outer knots
    if delta_knots not in ("design", "all"):
        raise ValueError(f"delta_knots must be design or all, not {delta_knots}")
    for h in heldout:
        h["interpolated_kcalmol"] = float(np.interp(h["r_angstrom"], kr, kv))
        h["difference_kcalmol"] = h["interpolated_kcalmol"] - h["delta_kcalmol"]
        h["pass_0p1"] = abs(h["difference_kcalmol"]) <= 0.1
    keep = e_mp2 + delta <= E_DROP_KCALMOL
    if not keep[i0]:
        raise ValueError(f"{path}: the QM minimum lies above +{E_DROP_KCALMOL} kcal/mol")
    return Curve(
        system=doc["system"], source=repo_rel(path), sha256=sha256(path), elements=elements,
        partner_nm=partner_nm, anchor=anchor, partner_charge=int(doc.get("partner_charge", 0)),
        li_nm=li_nm[keep], offsets_angstrom=offsets[keep], r_angstrom=r[keep],
        e_mp2cbs_kcalmol=e_mp2[keep], delta_kcalmol=delta[keep], delta_knots=knots,
        heldout_delta=heldout, i0=int(keep[:i0].sum()),
        dropped_offsets_angstrom=offsets[~keep].tolist(),
    )  # fmt: skip


# --- atom mapping: package template ↔ QM geometry --------------------------------------------------


def perceive_bonds(elements: Sequence[str], xyz_nm: np.ndarray) -> np.ndarray:
    """Boolean bond matrix of a QM geometry: closer than BOND_MAX_NM, and never two H (geminal
    H–H is 0.178 nm)."""
    d = np.linalg.norm(xyz_nm[:, None] - xyz_nm[None], axis=2)
    hh = np.array([e == "H" for e in elements])
    return (d < BOND_MAX_NM) & ~np.eye(len(elements), dtype=bool) & ~(hh[:, None] & hh[None])


def geometry_mappings(
    elements: Sequence[str],
    bonds: Sequence[Sequence[int]],
    qm_elements: Sequence[str],
    qm_nm: np.ndarray,
    limit: int = 100_000,
) -> list[list[int]]:
    """Every bijection template atom → QM atom that keeps elements and bonds.

    The QM bond graph (perceive_bonds) must equal the template's under the mapping. Several
    mappings differ by the molecule's symmetry.
    """
    n = len(elements)
    if sorted(elements) != sorted(qm_elements):
        return []
    qbond = perceive_bonds(qm_elements, qm_nm)
    if int(qbond.sum()) // 2 != len(bonds):
        return []
    nb: list[set[int]] = [set() for _ in range(n)]
    for a, b in bonds:
        nb[a].add(b)
        nb[b].add(a)
    order: list[int] = []  # BFS order, so that each atom after the first has a placed neighbour
    for start in range(n):
        if start in order:
            continue
        queue = [start]
        while queue:
            a = queue.pop(0)
            if a not in order:
                order.append(a)
                queue += sorted(nb[a] - set(order))
    out: list[list[int]] = []
    pi = [-1] * n
    used = [False] * n

    def place(k: int) -> None:
        if len(out) >= limit:
            return
        if k == n:
            out.append(pi.copy())
            return
        a = order[k]
        for q in range(n):
            if used[q] or qm_elements[q] != elements[a] or int(qbond[q].sum()) != len(nb[a]):
                continue
            if any(pi[b] >= 0 and not qbond[q, pi[b]] for b in nb[a]):
                continue
            pi[a], used[q] = q, True
            place(k + 1)
            pi[a], used[q] = -1, False

    place(0)
    return out


# --- packages (system.json only: the QM geometry replaces the package positions) -----------------


@dataclasses.dataclass
class PackageFF:
    source: str
    sha256: str
    rule: str
    atom_types: dict[str, dict]
    overrides: dict[tuple[str, str], tuple[float, float]]
    molecule_types: dict[str, dict]

    def lj(self, ta: str, tb: str) -> tuple[float, float]:
        """σ (nm), ε (kJ/mol) of a type pair: the package's override, else the rule."""
        hit = self.overrides.get((ta, tb)) or self.overrides.get((tb, ta))
        if hit is not None:
            return hit
        a, b = self.atom_types[ta], self.atom_types[tb]
        s = (math.sqrt(a["sigma_nm"] * b["sigma_nm"]) if self.rule == "geometric"
             else 0.5 * (a["sigma_nm"] + b["sigma_nm"]))  # fmt: skip
        return s, math.sqrt(a["epsilon_kjmol"] * b["epsilon_kjmol"])

    def li_type(self) -> tuple[str, float]:
        hits = [mt for mt in self.molecule_types.values()
                if len(mt["atoms"]) == 1 and mt["atoms"][0]["element"] == "Li"]  # fmt: skip
        if len(hits) != 1:
            raise ValueError(f"{self.source}: needs exactly one Li⁺ molecule type")
        return hits[0]["atoms"][0]["type"], float(hits[0]["atoms"][0]["charge_e"])


def load_package_ff(path: Path) -> PackageFF:
    f = Path(path) / "system.json"
    doc = json.loads(f.read_text(encoding="utf-8"))
    ff = doc.get("forcefield")
    if ff is None:
        raise ValueError(f"{path}: not parameterized")
    if ff.get("drude"):
        raise ValueError(
            f"{path}: a polarizable package; the fixed-charge model reads 0.1 packages"
        )
    ov = {tuple(o["types"]): (float(o["sigma_nm"]), float(o["epsilon_kjmol"]))
          for o in ff.get("pair_overrides", [])}  # fmt: skip
    return PackageFF(repo_rel(Path(path)), sha256(f), ff["combination_rule"], ff["atom_types"], ov,
                     doc["molecule_types"])  # fmt: skip


def match_partner(pkg: PackageFF, curve: Curve) -> tuple[str, list[int]]:
    """(molecule type, mapping template → QM) of the package molecule that is the curve's partner.

    Refuses a match whose symmetry-equivalent mappings disagree in charge (> 1e-4 e) or LJ type
    parameters: the choice among them would then change the result.
    """
    found = []
    for name, mt in pkg.molecule_types.items():
        el = [a["element"] for a in mt["atoms"]]
        bonds = [b["atoms"] for b in mt.get("bonds", [])]
        maps = geometry_mappings(el, bonds, curve.elements, curve.partner_nm)
        if maps:
            found.append((name, maps))
    if len(found) != 1:
        raise ValueError(
            f"{curve.system}: {len(found)} package molecule types match the QM partner"
        )
    name, maps = found[0]
    atoms = pkg.molecule_types[name]["atoms"]
    ref = None
    for m in maps:
        inv = [0] * len(m)
        for a, q in enumerate(m):
            inv[q] = a
        key = [(atoms[inv[q]]["charge_e"], pkg.atom_types[atoms[inv[q]]["type"]]["sigma_nm"],
                pkg.atom_types[atoms[inv[q]]["type"]]["epsilon_kjmol"]) for q in range(len(m))]  # fmt: skip
        if ref is None:
            ref = key
        elif any(abs(x[0] - y[0]) > 1e-4 or x[1:] != y[1:] for x, y in zip(key, ref, strict=True)):
            raise ValueError(f"{curve.system}: symmetry-equivalent atoms differ in charge or LJ")
    return name, maps[0]


# --- force-field models -----------------------------------------------------------------------------


class Model:
    """E_int pieces of one curve's force field, all in kJ/mol at Li⁺ positions in nm."""

    curve: Curve
    pair_atoms: np.ndarray  # partner indices of the fitted pair type
    alpha_nm3: np.ndarray | None  # lumped atomic α per partner atom (for C4 forms)
    polarizable_li: bool
    polarizable: np.ndarray  # per partner atom

    def e_rest(self, li_nm: np.ndarray, q_li: float) -> np.ndarray:
        """Everything but the fitted pair term."""
        raise NotImplementedError

    def e_elec(self, li_nm: np.ndarray, q_li: float) -> np.ndarray:
        """The electrostatic part of E_int (Coulomb; with Drude particles also induction)."""
        raise NotImplementedError

    def describe(self) -> dict:
        raise NotImplementedError


class FixedChargeModel(Model):
    """Point charges and LJ of a fixed-charge package (e.g. M1)."""

    def __init__(self, pkg: PackageFF, curve: Curve, alpha_A3: np.ndarray | None = None):
        self.curve, self.pkg = curve, pkg
        self.li_type, self.q_li_pkg = pkg.li_type()
        self.molecule, m = match_partner(pkg, curve)
        self.template_to_qm = list(m)  # template atom a sits at QM index m[a]
        atoms = pkg.molecule_types[self.molecule]["atoms"]
        inv = [0] * len(m)
        for a, q in enumerate(m):
            inv[q] = a
        self.types = [atoms[inv[q]]["type"] for q in range(len(m))]
        self.q_pkg = np.array([atoms[inv[q]]["charge_e"] for q in range(len(m))], float)
        self.net_pkg = float(self.q_pkg.sum())
        if (curve.partner_charge == 0) != (abs(self.net_pkg) < 1e-6):
            raise ValueError(f"{curve.system}: QM partner charge {curve.partner_charge}, package "
                             f"net charge {self.net_pkg:+.4f}")  # fmt: skip
        d0 = np.linalg.norm(curve.partner_nm - curve.li_nm[curve.i0], axis=1)
        self.pair_type = self.types[int(d0.argmin())]
        self.pair_atoms = np.array([j for j, t in enumerate(self.types) if t == self.pair_type])
        lj = [pkg.lj(self.li_type, t) for t in self.types]
        self.sigma = np.array([x[0] for x in lj])
        self.epsilon = np.array([x[1] for x in lj])
        self.alpha_nm3 = (
            None if alpha_A3 is None else np.asarray(alpha_A3, float) * ANGSTROM3_IN_NM3
        )
        self.polarizable_li = False
        self.polarizable = np.zeros(len(m), dtype=bool)

    def partner_charges(self, q_li: float) -> np.ndarray:
        """Ion charges move with Li⁺: a charged partner carries ∓q_li in total."""
        if self.curve.partner_charge == 0:
            return self.q_pkg
        return self.q_pkg * (self.curve.partner_charge * q_li / self.net_pkg)

    def _r(self, li_nm: np.ndarray) -> np.ndarray:
        return np.linalg.norm(
            np.atleast_2d(li_nm)[:, None, :] - self.curve.partner_nm[None], axis=2
        )

    def e_elec(self, li_nm: np.ndarray, q_li: float) -> np.ndarray:
        r = self._r(li_nm)
        return COULOMB_KJMOL_NM * q_li * (self.partner_charges(q_li)[None] / r).sum(axis=1)

    def e_lj_rest(self, li_nm: np.ndarray) -> np.ndarray:
        r = self._r(li_nm)
        keep = np.ones(len(self.types), dtype=bool)
        keep[self.pair_atoms] = False
        x6 = (self.sigma[None] / r) ** 6
        return (4.0 * self.epsilon[None] * (x6 * x6 - x6))[:, keep].sum(axis=1)

    def e_rest(self, li_nm: np.ndarray, q_li: float) -> np.ndarray:
        return self.e_elec(li_nm, q_li) + self.e_lj_rest(li_nm)

    def e_lj_pair_package(self, li_nm: np.ndarray) -> np.ndarray:
        """The package's own LJ on the pair type (what the fitted term replaces)."""
        r = self._r(li_nm)[:, self.pair_atoms]
        x6 = (self.sigma[self.pair_atoms][None] / r) ** 6
        return (4.0 * self.epsilon[self.pair_atoms][None] * (x6 * x6 - x6)).sum(axis=1)

    def describe(self) -> dict:
        return {"model": "fixed-charge", "package": self.pkg.source,
                "package_system_json_sha256": self.pkg.sha256, "molecule_type": self.molecule,
                "li_type": self.li_type, "q_li_package_e": self.q_li_pkg,
                "pair_types": [self.li_type, self.pair_type],
                "pair_atoms_qm_order": self.pair_atoms.tolist()}  # fmt: skip


class DrudeModel(Model):
    """R1 (POL-R1 §3.1, §3.3): Drude particles relaxed at fixed cores.

    Topology, bonded terms and the solvent LJ come from a fixed-charge package of the base set
    (e.g. tools/ffcheck/build_packages.sh's m0_*); Li⁺ takes `li_lj` (R1: Dang's, as R0, from
    docs/research/opls-pol/lj.json); q' and the lumped α of every atom, Li⁺ included, come from a
    POL-R1 parameter file (tools/qm/pol_r1_params.py) by template atom name. The form constants and
    the electrostatics are tools/ffcheck/li_binding_drude.py's; `exclusion="screened"` is spec
    0.2.0's "all-drude-pairs". The cores are massless during the relaxation, so OpenMM's minimizer
    moves only the Drude particles. The ions are at ±1.

    `self_polarization=False` is a diagnostic, not R1: the q′–dipole terms inside the partner get
    weight 0 (the Thole dipole–dipole terms stay), so that the isolated partner carries its q′ and no
    induced dipoles. In R1 the partner's own q′ induce dipoles in it (1-4 and farther pairs), also
    without Li⁺. The Coulomb and LJ terms inside the rigid partner that this drops cancel in E_int.
    """

    def __init__(self, package: Path, curve: Curve, params: dict, *, li_lj: tuple[float, float],
                 exclusion: str = "screened", tt: bool = True,
                 self_polarization: bool = True):  # fmt: skip
        import li_binding_drude as lbd
        import oracle

        if exclusion not in ("screened", "exclude"):
            raise ValueError(f"exclusion must be screened or exclude, not {exclusion}")
        if not self_polarization and exclusion != "screened":
            raise ValueError("self_polarization=False needs the screened reading")
        self.self_polarization = self_polarization
        self.curve, self.exclusion, self.tt, self.li_lj = curve, exclusion, tt, li_lj
        self.pkg = load_package_ff(package)
        self.molecule, m = match_partner(self.pkg, curve)
        self.template_to_qm = list(m)
        doc = json.loads((Path(package) / "system.json").read_text(encoding="utf-8"))
        top = oracle.load_topology(package)
        li, partner, off = None, None, 0
        for comp in doc["components"]:
            mt = doc["molecule_types"][comp["molecule_type"]]
            n = len(mt["atoms"])
            if comp["molecule_type"] == self.molecule and partner is None:
                partner = list(range(off, off + n))
            if n == 1 and mt["atoms"][0]["element"] == "Li":
                li = off
            off += n * comp["count"]
        if li is None or partner is None:
            raise ValueError(f"{package}: needs one Li⁺ and the partner {self.molecule}")
        if not self_polarization:
            inside = list(itertools.combinations(partner, 2))
            top = dataclasses.replace(top, excluded=inside, pairs14=[])
        self.top, self.li, self.partner = top, li, partner
        self.others = [i for i in range(top.n_atoms) if i != li and i not in partner]
        atoms = self.pkg.molecule_types[self.molecule]["atoms"]
        species = params["species"]
        if self.molecule not in species or "Li" not in species:
            raise ValueError(f"the parameter file has no {self.molecule} or no Li")
        by_name = {a["name"]: a for a in species[self.molecule]["atoms"]}
        sites = []
        for a in atoms:
            hit = by_name.get(a["name"])
            if hit is None or hit["element"] != a["element"]:
                raise ValueError(f"{self.molecule}.{a['name']}: not in the parameter file")
            alpha = hit["alpha_lumped_A3"]
            sites.append((float(hit["q_e"]), None if a["element"] == "H" or alpha <= 0
                          else alpha * ANGSTROM3_IN_NM3))  # fmt: skip
        (li_atom,) = species["Li"]["atoms"]
        self.alpha_li_nm3 = li_atom["alpha_lumped_A3"] * ANGSTROM3_IN_NM3
        self.q_prime = np.array([sites[a][0] for a in np.argsort(m)])  # QM order
        alpha_t = np.array([0.0 if x[1] is None else x[1] for x in sites])
        self.alpha_nm3 = alpha_t[np.argsort(m)]
        self.polarizable_li = self.alpha_li_nm3 > 0
        self.polarizable = self.alpha_nm3 > 0
        d0 = np.linalg.norm(curve.partner_nm - curve.li_nm[curve.i0], axis=1)
        types_q = [atoms[a]["type"] for a in np.argsort(m)]
        self.types = types_q
        self.pair_type = types_q[int(d0.argmin())]
        self.pair_atoms = np.array([j for j, t in enumerate(types_q) if t == self.pair_type])
        lj = []
        for t in types_q:
            at = self.pkg.atom_types[t]
            s_ = (math.sqrt(li_lj[0] * at["sigma_nm"]) if self.pkg.rule == "geometric"
                  else 0.5 * (li_lj[0] + at["sigma_nm"]))  # fmt: skip
            lj.append((s_, math.sqrt(li_lj[1] * at["epsilon_kjmol"])))
        self.sigma = np.array([x[0] for x in lj])
        self.epsilon = np.array([x[1] for x in lj])
        common = {"solvent_atoms": partner, "solvent_name": self.molecule, "sites_params": sites,
                  "li_params": (1.0, self.alpha_li_nm3), "exclusion": exclusion, "tt": tt,
                  "lj_override": {li: li_lj}}  # fmt: skip
        self._cplx = lbd.build(top, li=li, decouple=self.others, **common)
        # the pair type's own LJ leaves E_rest: subtract it (the fitted term replaces it)
        pair_q = set(self.pair_atoms.tolist())
        pa = [(partner[a], m[a]) for a in range(len(m)) if m[a] in pair_q]
        terms = np.array([[-4 * self.epsilon[j] * self.sigma[j] ** 12,
                           -4 * self.epsilon[j] * self.sigma[j] ** 6, 0.0] for _, j in pa])  # fmt: skip
        self._cplx.system.addForce(pair_force(li, [i for i, _ in pa], terms))
        alone = lbd.build(top, li=None, decouple=[*self.others, li], **common)
        for ds in (self._cplx, alone):
            for i in range(top.n_atoms):
                ds.system.setParticleMass(i, 0.0)
        base = np.zeros((top.n_atoms, 3))
        if self.others:  # other molecules of the package (PF₆⁻): decoupled and far away
            far = top.positions_nm[self.others]
            base[self.others] = far - far.mean(axis=0) + np.array([0.0, 0.0, 100.0])
        base[partner] = curve.partner_nm[np.array(m)]
        self._base = base
        x = base.copy()
        x[li] = [-100.0, 0.0, 0.0]
        self._lbd = lbd
        self.e_alone = self._relaxed(alone, x)
        self._cache: dict[tuple[float, ...], float] = {}

    def _relaxed(self, ds, atom_pos: np.ndarray) -> float:
        import openmm as mm

        pos = self._lbd.initial_positions(ds, atom_pos)
        ctx = _context(ds.system, pos)
        mm.LocalEnergyMinimizer.minimize(ctx, 1e-6, 0)
        st = ctx.getState(getEnergy=True, getPositions=True)
        moved = np.abs(st.getPositions(asNumpy=True).value_in_unit(mm.unit.nanometer)[:len(atom_pos)]
                       - atom_pos).max()  # fmt: skip
        if moved > 1e-9:
            raise RuntimeError(f"a core moved by {moved} nm during the Drude relaxation")
        return st.getPotentialEnergy().value_in_unit(mm.unit.kilojoule_per_mole)

    def e_rest(self, li_nm: np.ndarray, q_li: float) -> np.ndarray:
        if abs(q_li - 1.0) > 1e-12:
            raise Refused("the Drude model (R1) runs the ions at ±1")
        out = []
        for p in np.atleast_2d(li_nm):
            key = tuple(np.round(p, 12))
            if key not in self._cache:
                x = self._base.copy()
                x[self.li] = p
                self._cache[key] = self._relaxed(self._cplx, x) - self.e_alone
            out.append(self._cache[key])
        return np.array(out)

    def e_lj_rest(self, li_nm: np.ndarray) -> np.ndarray:
        r = np.linalg.norm(np.atleast_2d(li_nm)[:, None, :] - self.curve.partner_nm[None], axis=2)
        keep = np.ones(len(self.types), dtype=bool)
        keep[self.pair_atoms] = False
        x6 = (self.sigma[None] / r) ** 6
        return (4.0 * self.epsilon[None] * (x6 * x6 - x6))[:, keep].sum(axis=1)

    def e_elec(self, li_nm: np.ndarray, q_li: float) -> np.ndarray:
        return self.e_rest(li_nm, q_li) - self.e_lj_rest(li_nm)

    def describe(self) -> dict:
        return {"model": "drude", "package": self.pkg.source,
                "package_system_json_sha256": self.pkg.sha256, "molecule_type": self.molecule,
                "exclusion": self.exclusion, "tang_toennies": self.tt,
                "self_polarization": self.self_polarization,
                "li_lj_sigma_nm_epsilon_kjmol": list(self.li_lj),
                "pair_types": ["Li+ (Drude core)", self.pair_type],
                "pair_atoms_qm_order": self.pair_atoms.tolist()}  # fmt: skip


# --- forms: design matrices ---------------------------------------------------------------------


def check_form(model: Model, form: str, target: str, q_run: float) -> None:
    """Raise Refused for combinations that count a term twice or are undefined."""
    if form not in FORMS:
        raise Refused(f"unknown form {form}")
    if target not in TARGETS:
        raise Refused(f"unknown target {target}")
    if form in ALPHA_FORMS and model.alpha_nm3 is None:
        raise Refused(f"{form} needs the atomic α of the partner (--alpha-results)")
    c4 = c4_atoms(model, form)
    if len(c4) and (model.polarizable_li or model.polarizable[c4].any()):
        raise Refused(f"{form} on {model.curve.system}: a C4 term on a pair with a Drude particle "
                      "counts the induction twice")  # fmt: skip
    if target == "iii":
        if form not in C4_FORMS:
            raise Refused("target iii (ions at ±1 plus C4) needs a form with C4")
        if abs(q_run - 1.0) > 1e-12:
            raise Refused("target iii runs the ions at ±1: q_run must be 1")
    if (model.polarizable_li or model.polarizable.any()) and abs(q_run - 1.0) > 1e-12:
        raise Refused("the Drude model (R1) runs the ions at ±1: q_run must be 1")


def c4_atoms(model: Model, form: str) -> np.ndarray:
    """Partner atoms whose pair with Li⁺ carries a C4 term in this form."""
    if form == "12-6-4":
        return model.pair_atoms
    if form == "12-6-4uniform":
        return np.arange(len(model.curve.elements))
    if form in ALPHA_FORMS:
        return np.flatnonzero(model.alpha_nm3 > 0)
    return np.array([], dtype=int)


def q_fit(target: str, q_run: float) -> float:
    """The Li⁺ charge at which the model function is compared with QM (target ii: full charge)."""
    return q_run if target == "i" else 1.0


def columns(model: Model, form: str, li_nm: np.ndarray) -> tuple[list[str], np.ndarray]:
    """Names and design matrix (points × coefficients) of the fitted part of E_pair (kJ/mol)."""
    r = np.linalg.norm(np.atleast_2d(li_nm)[:, None, :] - model.curve.partner_nm[None], axis=2)
    rp = r[:, model.pair_atoms]
    names = ["A_kjmol_nm12", "B_kjmol_nm6"]
    cols = [(rp**-12).sum(axis=1), -(rp**-6).sum(axis=1)]
    if form == "12-6-4":
        names.append("C4_kjmol_nm4")
        cols.append(-(rp**-4).sum(axis=1))
    elif form == "12-6-4alpha":
        names.append("kappa_kjmol_nm")  # C4_j = κ α_j (α in nm³)
        cols.append(-(model.alpha_nm3[None] * r**-4).sum(axis=1))
    elif form == "12-6-4uniform":
        names.append("C4_all_kjmol_nm4")  # one C4 on every partner atom
        cols.append(-(r**-4).sum(axis=1))
    return names, np.column_stack(cols)


def fixed_offset(model: Model, form: str, li_nm: np.ndarray, q: float) -> np.ndarray:
    """The non-fitted part of E_pair: the bracket's C4_j = ½ k_e q² α_j."""
    if form != "12-6-bracket":
        return np.zeros(len(np.atleast_2d(li_nm)))
    r = np.linalg.norm(np.atleast_2d(li_nm)[:, None, :] - model.curve.partner_nm[None], axis=2)
    return -(0.5 * COULOMB_KJMOL_NM * q * q * model.alpha_nm3[None] * r**-4).sum(axis=1)


# --- non-negative least squares (Lawson & Hanson 1974, ch. 23) -------------------------------------


def nnls(a: np.ndarray, b: np.ndarray, max_iter: int = 500) -> np.ndarray:
    """min ‖a x − b‖ subject to x ≥ 0 (active-set method); columns should be scaled."""
    m, n = a.shape
    x = np.zeros(n)
    passive = np.zeros(n, dtype=bool)
    tol = 10 * np.finfo(float).eps * np.linalg.norm(a, 1) * max(m, n)
    for _ in range(max_iter):
        w = a.T @ (b - a @ x)
        if passive.all() or (w[~passive] <= tol).all():
            return x
        j = int(np.argmax(np.where(passive, -np.inf, w)))
        passive[j] = True
        while True:
            z = np.zeros(n)
            z[passive] = np.linalg.lstsq(a[:, passive], b, rcond=None)[0]
            if (z[passive] > 0).all():
                x = z
                break
            neg = passive & (z <= 0)
            step = np.min(x[neg] / (x[neg] - z[neg]))
            x = x + step * (z - x)
            passive &= x > tol
            x[~passive] = 0.0
    raise RuntimeError("nnls did not converge")


# --- the fit ----------------------------------------------------------------------------------------


@dataclasses.dataclass
class Prepared:
    """One curve made ready for a form and target: E_model = offset + F c, against target."""

    model: Model
    names: list[str]
    f: np.ndarray  # (m, k)
    offset_kjmol: np.ndarray  # (m,)
    target_kjmol: np.ndarray  # (m,)
    b_kcalmol: np.ndarray  # (m,)
    q_fit: float


def prepare(model: Model, form: str, target: str, q_run: float, bands: Bands) -> Prepared:
    check_form(model, form, target, q_run)
    c = model.curve
    q = q_fit(target, q_run)
    names, f = columns(model, form, c.li_nm)
    e_qm = c.e_qm_kcalmol * KCAL_IN_KJ
    if target == "ii":  # E_FF − E_elec(q_run) against E_QM − E_elec(full charge)
        rest = model.e_rest(c.li_nm, q_run) - model.e_elec(c.li_nm, q_run)
        tgt = e_qm - model.e_elec(c.li_nm, 1.0)
    else:
        rest = model.e_rest(c.li_nm, q)
        tgt = e_qm
    return Prepared(model, names, f, rest + fixed_offset(model, form, c.li_nm, q), tgt,
                    bands.weight(c.e_qm_kcalmol), q)  # fmt: skip


def solve(preps: Sequence[Prepared]) -> dict:
    """Weighted NNLS over the stacked curves (one shared coefficient vector)."""
    w = np.concatenate([1.0 / (p.b_kcalmol * KCAL_IN_KJ) for p in preps])
    f = np.vstack([p.f for p in preps]) * w[:, None]
    y = np.concatenate([p.target_kjmol - p.offset_kjmol for p in preps]) * w
    scale = np.linalg.norm(f, axis=0)
    coef = nnls(f / scale, y) / scale
    res = f @ coef - y
    n, k = f.shape
    free = coef > 0
    dof = n - int(free.sum())
    cov = np.full((k, k), np.nan)
    if free.any() and dof > 0:
        jf = f[:, free]
        cf = np.linalg.inv(jf.T @ jf) * float(res @ res) / dof
        cov[np.ix_(free, free)] = cf
    return {
        "coef": coef,
        "cov": cov,
        "chi2": float(res @ res),
        "dof": dof,
        "active": (~free).tolist(),
    }


def sigma_epsilon(coef: np.ndarray, cov: np.ndarray) -> dict:
    """σ, ε (and their delta-method SEs) from A = 4εσ¹², B = 4εσ⁶."""
    a, b = float(coef[0]), float(coef[1])
    out: dict = {"degenerate": None}
    if a <= 0:
        out["degenerate"] = "A = 0: no repulsive wall"
        return out
    if b <= 0:
        out["degenerate"] = "B = 0: ε = 0, σ undefined (pure r⁻¹² repulsion)"
        return out
    sig, eps = (a / b) ** (1 / 6), b * b / (4 * a)
    g = np.array([[sig / (6 * a), -sig / (6 * b)], [-b * b / (4 * a * a), b / (2 * a)]])
    c2 = cov[:2, :2]
    se = np.sqrt(np.diag(g @ c2 @ g.T)) if np.isfinite(c2).all() else [math.nan, math.nan]
    out.update({"sigma_nm": sig, "epsilon_kjmol": eps, "sigma_se_nm": float(se[0]),
                "epsilon_se_kjmol": float(se[1])})  # fmt: skip
    return out


def model_line(prep: Prepared, form: str, target: str, coef: np.ndarray,
               r_angstrom: np.ndarray) -> np.ndarray:  # fmt: skip
    """The fitted model function along the scan line (kJ/mol), the one compared with QM."""
    m, c = prep.model, prep.model.curve
    li = c.li_at(r_angstrom)
    q = prep.q_fit
    if target == "ii":  # SR part + full-charge electrostatics: the q = 1 force field
        e = m.e_rest(li, 1.0)
    else:
        e = m.e_rest(li, q)
    return e + fixed_offset(m, form, li, q) + columns(m, form, li)[1] @ coef


def line_minimum(fn: Callable[[np.ndarray], np.ndarray], lo: float, hi: float,
                 step: float = 0.005) -> tuple[float | None, float | None]:  # fmt: skip
    """(r, E) of the lowest interior minimum of fn on [lo, hi] (Å); None if it lies on an edge."""
    r = np.arange(lo, hi + 0.5 * step, step)
    e = fn(r)
    k = int(np.argmin(e))
    if k == 0 or k == len(r) - 1:
        return None, None
    a, b = r[k - 1], r[k + 1]
    g = (math.sqrt(5) - 1) / 2
    x1, x2 = b - g * (b - a), a + g * (b - a)
    f1, f2 = fn(np.array([x1]))[0], fn(np.array([x2]))[0]
    while b - a > 1e-6:
        if f1 < f2:
            b, x2, f2 = x2, x1, f1
            x1 = b - g * (b - a)
            f1 = fn(np.array([x1]))[0]
        else:
            a, x1, f1 = x1, x2, f2
            x2 = a + g * (b - a)
            f2 = fn(np.array([x2]))[0]
    x = 0.5 * (a + b)
    return float(x), float(fn(np.array([x]))[0])


def evaluate(prep: Prepared, form: str, target: str, coef: np.ndarray, bands: Bands) -> dict:
    """Residuals and bands L1–L3 of one curve under given coefficients."""
    c = prep.model.curve
    e_model = prep.offset_kjmol + prep.f @ coef
    res = (e_model - prep.target_kjmol) / KCAL_IN_KJ  # kcal/mol
    z = res / prep.b_kcalmol
    r0 = float(c.r_angstrom[c.i0])
    rmin, _ = line_minimum(lambda r: model_line(prep, form, target, coef, r),
                              max(0.8, float(c.r_angstrom.min()) - 0.3),
                              float(c.r_angstrom.max()))  # fmt: skip
    l1 = abs(res[c.i0]) <= prep.b_kcalmol[c.i0]
    rms = float(np.sqrt(np.mean(z * z)))
    out = {
        "residual_kcalmol": [round(float(x), 4) for x in res],
        "z": [round(float(x), 4) for x in z],
        "weighted_rms": round(rms, 4),
        "max_abs_z": round(float(np.abs(z).max()), 4),
        "residual_at_min_kcalmol": round(float(res[c.i0]), 4),
        "b_at_min_kcalmol": round(float(prep.b_kcalmol[c.i0]), 4),
        "ff_min_offset_angstrom": None if rmin is None else round(rmin - r0, 4),
        "L1": bool(l1),
        "L2": bool(rms <= bands.l2_rms and np.abs(z).max() <= bands.l2_max),
        "L3": bool(rmin is not None and abs(rmin - r0) <= bands.l3_angstrom),
    }
    return out


def l4(results: dict[str, dict], bands: Bands) -> list[dict]:
    """L4: differences at the minima, |res_X(r0) − res_Y(r0)| (the QM difference cancels)."""
    out = []
    for x, y in L4_PAIRS:
        if x in results and y in results:
            d = results[x]["residual_at_min_kcalmol"] - results[y]["residual_at_min_kcalmol"]
            out.append({"pair": f"{x} - {y}", "error_kcalmol": round(d, 4),
                        "pass": abs(d) <= bands.l4_kcalmol})  # fmt: skip
        else:
            out.append({"pair": f"{x} - {y}", "error_kcalmol": None, "pass": None,
                        "note": "a curve is missing"})  # fmt: skip
    return out


def fit_case(models: dict[str, Model], form: str, target: str, q_run: float, variant: str,
             shared: Sequence[str], bands: Bands) -> dict:  # fmt: skip
    """One (form, target, q_run, variant): coefficients, residuals and bands for every curve."""
    preps = {k: prepare(m, form, target, q_run, bands) for k, m in models.items()}
    out: dict = {"form": form, "target": target, "q_run_e": q_run,
                 "q_fit_e": q_fit(target, q_run), "variant": variant, "curves": {}}  # fmt: skip
    if variant == "P":
        for k, p in preps.items():
            sol = solve([p])
            ev = evaluate(p, form, target, sol["coef"], bands)
            ev["fit"] = _fit_record(p.names, sol)
            ev["role"] = "fitted"
            out["curves"][k] = ev
    elif variant == "S":
        fitted = [k for k in shared if k in preps]
        if not fitted:
            raise ValueError(f"variant S: none of {list(shared)} among the curves")
        if len({tuple(preps[k].names) for k in fitted}) != 1:
            raise ValueError("variant S: the curves do not share one set of coefficients")
        sol = solve([preps[k] for k in fitted])
        out["fit"] = _fit_record(preps[fitted[0]].names, sol)
        out["shared"] = fitted
        for k, p in preps.items():
            ev = evaluate(p, form, target, sol["coef"], bands)
            ev["role"] = "fitted" if k in fitted else "held out"
            out["curves"][k] = ev
    else:
        raise ValueError(f"unknown variant {variant}")
    out["L4"] = l4(out["curves"], bands)
    return out


def _fit_record(names: list[str], sol: dict) -> dict:
    se = np.sqrt(np.diag(sol["cov"]))
    rec = {"coefficients": {n: float(c) for n, c in zip(names, sol["coef"], strict=True)},
           "standard_errors": {n: float(s) for n, s in zip(names, se, strict=True)},
           "at_zero_bound": [n for n, a in zip(names, sol["active"], strict=True) if a],
           "chi2": sol["chi2"], "dof": sol["dof"]}  # fmt: skip
    rec.update(sigma_epsilon(sol["coef"], sol["cov"]))
    return rec


# --- the fitted term as an OpenMM force: Li⁺(S)₄ clusters (D's step 1, POL-R1 L7) ---------------


def template_pair_terms(model: FixedChargeModel, form: str, coef: Sequence[float],
                        q: float) -> np.ndarray:  # fmt: skip
    """(a, b, c4) per template atom: the term to *add* to the package's Li⁺ LJ so that the pair
    carries the fitted E_pair, E = a/r¹² − b/r⁶ − c4/r⁴ (kJ/mol, nm).

    On the pair type the package's own 12-6 (A_pkg = 4εσ¹², B_pkg = 4εσ⁶) is subtracted, because
    the fitted term replaces it; C4 is added where the form puts it.
    """
    coef = np.asarray(coef, float)
    pair = set(model.pair_atoms.tolist())
    out = np.zeros((len(model.template_to_qm), 3))
    for a, j in enumerate(model.template_to_qm):
        if j in pair:
            s6 = model.sigma[j] ** 6
            out[a, 0] = coef[0] - 4.0 * model.epsilon[j] * s6 * s6
            out[a, 1] = coef[1] - 4.0 * model.epsilon[j] * s6
            if form == "12-6-4":
                out[a, 2] = coef[2]
        if form == "12-6-4uniform":
            out[a, 2] = coef[2]
        elif form == "12-6-4alpha":
            out[a, 2] = coef[2] * model.alpha_nm3[j]
        elif form == "12-6-bracket":
            out[a, 2] = 0.5 * COULOMB_KJMOL_NM * q * q * model.alpha_nm3[j]
    return out


def pair_force(li: int, atoms: Sequence[int], terms: np.ndarray):
    """CustomBondForce of the added Li⁺ pair terms (gas phase: no cutoff, no exclusions)."""
    import openmm as mm

    fc = mm.CustomBondForce("a/r^12 - b/r^6 - c4/r^4")
    for name in ("a", "b", "c4"):
        fc.addPerBondParameter(name)
    for j, t in zip(atoms, terms, strict=True):
        if np.any(t != 0.0):
            fc.addBond(int(li), int(j), [float(x) for x in t])
    return fc


@dataclasses.dataclass
class ClusterPackage:
    top: object  # oracle.Topology
    li: int
    pf6: list[int]
    instances: list[tuple[str, list[int]]]  # (molecule type, global atom indices, template order)
    molecule_types: dict


def load_cluster_package(path: Path) -> ClusterPackage:
    import oracle

    doc = json.loads((Path(path) / "system.json").read_text(encoding="utf-8"))
    top = oracle.load_topology(path)
    if top.pairs is not None:
        raise ValueError(f"{path}: package pair overrides are not supported here")
    li, pf6, inst, off = None, [], [], 0
    for comp in doc["components"]:
        mt = doc["molecule_types"][comp["molecule_type"]]
        n = len(mt["atoms"])
        for _ in range(comp["count"]):
            idx = list(range(off, off + n))
            if n == 1 and mt["atoms"][0]["element"] == "Li":
                li = idx[0]
            elif sum(a["charge_e"] for a in mt["atoms"]) < -1e-6:
                pf6 += idx
            else:
                inst.append((comp["molecule_type"], idx))
            off += n
    return ClusterPackage(top, li, pf6, inst, doc["molecule_types"])


def _context(system, pos):
    import openmm as mm

    ctx = mm.Context(system, mm.VerletIntegrator(0.001), mm.Platform.getPlatformByName("Reference"))
    ctx.setPositions(pos)
    return ctx


def _energy(ctx) -> float:
    import openmm as mm

    e = ctx.getState(getEnergy=True).getPotentialEnergy()
    return e.value_in_unit(mm.unit.kilojoule_per_mole)


def cluster_energies(cp: ClusterPackage, cluster: dict, models_by_molecule: dict, form: str | None,
                     coefs: dict, q: float) -> dict:  # fmt: skip
    """Relaxed E_bind and Li–O, and rigid E_int at the QM geometry, of one cluster (kcal/mol, Å).

    `form` None: the package as it is (no fitted term). Otherwise `coefs[molecule]` are the fitted
    coefficients of that solvent's curve. PF₆⁻ of the package is decoupled and far away.
    """
    import openmm as mm
    import oracle

    top = cp.top
    q_e = top.charges_e.copy()
    eps = top.epsilon_kjmol.copy()
    q_e[cp.li] = q
    for i in cp.pf6:
        q_e[i], eps[i] = 0.0, 0.0
    qm_xyz = np.array([a[1:] for a in cluster["complex_xyz"]], float) * NM_PER_ANGSTROM
    qm_el = [a[0] for a in cluster["complex_xyz"]]
    pos = top.positions_nm.copy()
    pos[cp.pf6] += np.array([0.0, 0.0, 100.0]) - pos[cp.pf6].mean(axis=0)
    pos[cp.li] = qm_xyz[0]
    alone = pos.copy()
    alone[cp.li] = [-100.0, 0.0, 0.0]
    k, used, carbonyl = 1, [False] * len(cp.instances), []
    for s_i, name in enumerate(cluster["solvents"]):
        mt = cp.molecule_types[name]
        n = len(mt["atoms"])
        el = [a["element"] for a in mt["atoms"]]
        bonds = [b["atoms"] for b in mt["bonds"]]
        slot = next(i for i, (m, _) in enumerate(cp.instances) if m == name and not used[i])
        used[slot] = True
        idx = cp.instances[slot][1]
        maps = geometry_mappings(el, bonds, qm_el[k : k + n], qm_xyz[k : k + n])
        sa = cluster["solvent_alone"][s_i]
        a_el = [a[0] for a in sa["xyz_alone"]]
        a_xyz = np.array([a[1:] for a in sa["xyz_alone"]], float) * NM_PER_ANGSTROM
        amaps = geometry_mappings(el, bonds, a_el, a_xyz)
        if not maps or not amaps or sa["name"] != name:
            raise ValueError(
                f"{cluster['start']}: solvent {s_i} ({name}) does not match its template"
            )
        pos[idx] = qm_xyz[k + np.array(maps[0])]
        alone[idx] = a_xyz[np.array(amaps[0])] + np.array([0.0, 50.0 * (s_i + 1), 0.0])
        mdl = models_by_molecule[name]
        carbonyl.append(idx[mdl.template_to_qm.index(int(mdl.pair_atoms[0]))])
        k += n
    if k != len(qm_el) or not all(used):
        raise ValueError(f"{cluster['start']}: atoms or solvents left over")

    def system(coupled: bool):
        qq, ee = q_e.copy(), eps.copy()
        if not coupled:
            qq[cp.li], ee[cp.li] = 0.0, 0.0
        sysm = oracle.molecular_system(dataclasses.replace(top, cell_nm=None, charges_e=qq,
                                                           epsilon_kjmol=ee))  # fmt: skip
        if coupled and form is not None:
            atoms, terms = [], []
            for name, idx in cp.instances:
                mdl = models_by_molecule[name]
                atoms += idx
                terms.append(template_pair_terms(mdl, form, coefs[name], q))
            sysm.addForce(pair_force(cp.li, atoms, np.vstack(terms)))
        return sysm

    def minimized(sysm, x):
        ctx = _context(sysm, x)
        mm.LocalEnergyMinimizer.minimize(ctx, 1e-6, 0)
        st = ctx.getState(getEnergy=True, getPositions=True)
        return (st.getPotentialEnergy().value_in_unit(mm.unit.kilojoule_per_mole),
                np.array(st.getPositions(asNumpy=True).value_in_unit(mm.unit.nanometer)))  # fmt: skip

    s_c, s_a = system(True), system(False)
    rigid_alone = pos.copy()
    rigid_alone[cp.li] = [-100.0, 0.0, 0.0]
    for s_i, (_, idx) in enumerate(cp.instances):
        rigid_alone[idx] += np.array([0.0, 50.0 * (s_i + 1), 0.0])
    e_int_rigid = _energy(_context(s_c, pos)) - _energy(_context(s_a, rigid_alone))
    e_c, x_c = minimized(s_c, pos)
    e_a, _ = minimized(s_a, alone)
    li_o = [float(np.linalg.norm(x_c[o] - x_c[cp.li])) / NM_PER_ANGSTROM for o in carbonyl]
    return {"e_bind_kcalmol": (e_c - e_a) / KCAL_IN_KJ, "e_int_rigid_kcalmol": e_int_rigid / KCAL_IN_KJ,
            "li_o_angstrom": li_o}  # fmt: skip


def qm_cluster_numbers(cluster: dict) -> dict:
    """E_bind (no counterpoise, all n) and E_int at the complex geometry (n with counterpoise)."""
    import pol_r1_common as prc

    kcal = prc.KJMOL_PER_HARTREE / KCAL_IN_KJ
    out = {"e_bind_kcalmol": float(cluster["e_bind_kcalmol"]),
           "li_o_angstrom": [x["li_o_angstrom"] for x in cluster["li_o_carbonyl"]],
           "counterpoise": bool(cluster["counterpoise"])}  # fmt: skip
    at = [s.get("e_at_complex_hartree") for s in cluster["solvent_alone"]]
    if all(a is not None for a in at):
        e = cluster["e_complex_hartree"] - cluster["e_li_hartree"] - sum(at)
        out["e_int_nocp_kcalmol"] = e * kcal
        out["e_int_cp_kcalmol"] = cluster.get("e_int_cp_at_complex_kcalmol")
    return out


def cmd_clusters(args) -> int:
    bands = Bands()
    fit = json.loads(args.fit.read_text(encoding="utf-8"))
    models, prov = build_models(args)
    for name, rec in fit["provenance"]["curves"].items():
        if name in prov["curves"] and rec["sha256"] != prov["curves"][name]["sha256"]:
            raise SystemExit(f"{name}: curve file differs from the one of {args.fit}")
        if (name in prov["curves"] and rec["package_system_json_sha256"]
                != prov["curves"][name]["package_system_json_sha256"]):  # fmt: skip
            raise SystemExit(f"{name}: package differs from the one of {args.fit}")
    by_mol = {m.molecule: m for m in models.values()}
    qm = json.loads(args.qm.read_text(encoding="utf-8"))
    qm = sorted(qm, key=lambda c: c["solvents"].count("EC"))
    packages = {}
    for c in qm:
        n = c["solvents"].count("EC")
        cp = load_cluster_package(args.cluster_packages / f"li_ec{n}_emc{4 - n}.ucsys")
        for name in set(c["solvents"]):
            mine = [a["charge_e"] for a in cp.molecule_types[name]["atoms"]]
            ref = [a["charge_e"] for a in by_mol[name].pkg.molecule_types[name]["atoms"]]
            if mine != ref:
                raise SystemExit(f"cluster package {n}: {name} is not the fit package's {name}")
        packages[n] = cp
    cases = [{"form": None, "target": None, "q_run_e": q, "q_fit_e": q, "variant": "package"}
             for q in args.q_li]  # fmt: skip
    cases += [c for c in fit["cases"] if (c["q_run_e"] in args.q_li or c["target"] == "ii")
              and c["form"] in args.form and c["variant"] in args.variant]  # fmt: skip
    if not args.package_reference:
        cases = [c for c in cases if c["form"] is not None]
    out_cases = []
    for case in cases:
        coefs = {}
        if case["form"] is not None:
            for cname, m in models.items():
                rec = case["fit"] if case["variant"] == "S" else case["curves"][cname]["fit"]
                coefs[m.molecule] = list(rec["coefficients"].values())
        rows = []
        for n, cp in sorted(packages.items()):
            c = next(x for x in qm if x["solvents"].count("EC") == n)
            ff = cluster_energies(cp, c, by_mol, case["form"], coefs, case["q_fit_e"])
            ref = qm_cluster_numbers(c)
            b = float(bands.weight(np.array([ref["e_bind_kcalmol"]]))[0])
            row = {"n_ec": n, "ff": ff, "qm": ref, "b_kcalmol": b,
                   "residual_e_bind_kcalmol": ff["e_bind_kcalmol"] - ref["e_bind_kcalmol"]}  # fmt: skip
            if "e_int_nocp_kcalmol" in ref:
                row["residual_e_int_rigid_nocp_kcalmol"] = (ff["e_int_rigid_kcalmol"]
                                                            - ref["e_int_nocp_kcalmol"])  # fmt: skip
            rows.append(row)
        e0_ff = rows[0]["ff"]["e_bind_kcalmol"]
        e0_qm = rows[0]["qm"]["e_bind_kcalmol"]
        for r in rows:
            r["delta_e_n_ff_kcalmol"] = r["ff"]["e_bind_kcalmol"] - e0_ff
            r["delta_e_n_qm_kcalmol"] = r["qm"]["e_bind_kcalmol"] - e0_qm
            r["residual_delta_e_n_kcalmol"] = r["delta_e_n_ff_kcalmol"] - r["delta_e_n_qm_kcalmol"]
        out_cases.append({k: case[k] for k in ("form", "target", "q_run_e", "q_fit_e", "variant")}
                         | {"clusters": rows})  # fmt: skip
    doc = {"format": FORMAT + "-clusters", "version": FORMAT_VERSION, "tool": TOOL,
           "git_head": git_head(), "fit": repo_rel(args.fit), "fit_sha256": sha256(args.fit),
           "qm": repo_rel(args.qm), "qm_sha256": sha256(args.qm),
           "status": "scratch; L7 is report-only (POL-R1 §3.5)", "cases": out_cases}  # fmt: skip
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(doc, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")
    print(cluster_table(doc))
    print(f"wrote {args.out}")
    return 0


def cluster_table(doc: dict) -> str:
    head = "form          tgt q_fit var | E_bind − QM per n = 0..4 | ΔE_n − QM, n = 1..4 | "
    lines = [head + "mean Li–O FF − QM (Å)"]
    for c in doc["cases"]:
        rows = c["clusters"]
        eb = " ".join(f"{r['residual_e_bind_kcalmol']:+6.1f}" for r in rows)
        de = " ".join(f"{r['residual_delta_e_n_kcalmol']:+5.2f}" for r in rows[1:])
        dr = np.mean([np.mean(r["ff"]["li_o_angstrom"]) - np.mean(r["qm"]["li_o_angstrom"])
                      for r in rows])  # fmt: skip
        lines.append(f"{c['form'] or 'package':13s} {c['target'] or '-':3s} {c['q_fit_e']:<5g} "
                     f"{c['variant']:3s} | {eb} | {de} | {dr:+.3f}")  # fmt: skip
    return "\n".join(lines)


# --- atomic α of POL-R1 (for the C4 forms) ----------------------------------------------------------


def pol_r1_alpha(
    curve: Curve, results: Path, descriptors: str = "snapshots"
) -> tuple[np.ndarray, dict]:
    """Lumped atomic α (Å³, α-V split of POL-R1 §2.3) per partner atom in QM order.

    Computed by tools/qm/pol_r1_params.py's species_entry from the r1_* results. Topologically
    equivalent atoms are averaged over the molecule's symmetry (the snapshot mean breaks it slightly).
    """
    import pol_r1_params as pp

    species = {"EC": "EC", "EMC": "EMC", "DMC": "DMC", "VC": "VC", "PC": "PC"}.get(curve.system)
    if species is None and curve.system.startswith("PF6"):
        species = "PF6"
    if species is None:
        raise ValueError(f"{curve.system}: no POL-R1 species")
    inputs: dict[str, str] = {}
    free_f = results / "r1_free_atoms.json"
    free = {e: v["alpha_iso_au"] for e, v in json.loads(free_f.read_text())["atoms"].items()}
    inputs[free_f.name] = sha256(free_f)
    with contextlib.redirect_stdout(io.StringIO()):
        entry = pp.species_entry(species, results, free, "mk", descriptors, inputs)
    m = json.loads((results / f"r1_minima_{species}.json").read_text())
    lumped = np.array([a["alpha_lumped_A3"] for a in entry["atoms"]], float)
    maps = geometry_mappings(m["elements"], m["bonds"], curve.elements, curve.partner_nm)
    if not maps:
        raise ValueError(f"{curve.system}: the POL-R1 template does not match the QM partner")
    acc = np.zeros(len(lumped))
    for mp in maps:
        acc[np.array(mp)] += lumped
    return acc / len(maps), {"species": species, "descriptors": descriptors, "inputs": inputs,
                             "n_symmetry_mappings": len(maps)}  # fmt: skip


# --- command line -----------------------------------------------------------------------------------


def git_head() -> str | None:
    try:
        return subprocess.run(["git", "-C", str(HERE.parent), "rev-parse", "HEAD"],
                              capture_output=True, text=True, check=True).stdout.strip()  # fmt: skip
    except (OSError, subprocess.CalledProcessError):
        return None


def build_models(args) -> tuple[dict[str, Model], dict]:
    curves = [load_curve(p, delta_knots=args.delta_knots) for p in args.curves]
    prov: dict = {"curves": {}, "alpha": {}}
    models: dict[str, Model] = {}
    need_alpha = any(f in ALPHA_FORMS for f in args.form)
    pkgs = [(p, load_package_ff(p)) for p in args.package]
    for c in curves:
        hits = []
        for path, pk in pkgs:
            try:
                match_partner(pk, c)
                hits.append((path, pk))
            except ValueError:
                pass
        if len(hits) != 1:
            raise SystemExit(f"{c.system}: {len(hits)} of the packages hold the QM partner")
        path, pkg = hits[0]
        alpha = None
        if need_alpha:
            alpha, info = pol_r1_alpha(c, args.alpha_results)
            prov["alpha"][c.system] = {**info, "alpha_lumped_A3_qm_order": alpha.round(6).tolist()}
        if args.model == "fixed-charge":
            models[c.system] = FixedChargeModel(pkg, c, alpha)
        else:
            import li_binding_drude as lbd

            if args.r1_params is None:
                raise SystemExit("--model drude needs --r1-params (tools/qm/pol_r1_params.py)")
            params = json.loads(args.r1_params.read_text(encoding="utf-8"))
            prov["r1_params"] = {"file": repo_rel(args.r1_params), "sha256": sha256(args.r1_params)}
            prov["li_lj"] = {"file": repo_rel(lbd.LJ_TABLE), "sha256": sha256(lbd.LJ_TABLE)}
            models[c.system] = DrudeModel(path, c, params, li_lj=lbd.paper_lj_li(),
                                          exclusion=args.drude_exclusion)  # fmt: skip
        prov["curves"][c.system] = {
            "file": c.source, "sha256": c.sha256, "levels": "mp2cbs-cv + δCCSD(T)/aDZ (interpolated)",
            "delta_knots": args.delta_knots, "delta_knots_r_angstrom": [k[0] for k in c.delta_knots],
            "heldout_delta": c.heldout_delta, "dropped_offsets_angstrom": c.dropped_offsets_angstrom,
            "e_qm_kcalmol": c.e_qm_kcalmol.round(4).tolist(), "r_angstrom": c.r_angstrom.tolist(),
            "offsets_angstrom": c.offsets_angstrom.tolist(), **models[c.system].describe(),
        }  # fmt: skip
    return models, prov


def cmd_fit(args) -> int:
    bands = Bands(args.band_floor, args.band_rel, args.l2_rms, args.l2_max, args.l3, args.l4)
    models, prov = build_models(args)
    cases, refused = [], []
    for form, q, variant in itertools.product(args.form, args.q_li, args.variant):
        try:
            cases.append(fit_case(models, form, args.target, q, variant, args.shared, bands))
        except Refused as e:
            refused.append({"form": form, "q_run_e": q, "variant": variant, "reason": str(e)})
    if refused and not cases:
        for r in refused:
            print("refused:", r["reason"], file=sys.stderr)
        return 2
    doc = {
        "format": FORMAT, "version": FORMAT_VERSION, "tool": TOOL, "git_head": git_head(),
        "design": "docs/design/POL-R1-qm-inputs.md §3.4-3.5; proposal D (2026-12-22), step 0",
        "status": "scratch: fitted values are not parameters; never into a template or package",
        "target": args.target, "forms": args.form, "q_run_e": args.q_li, "variants": args.variant,
        "shared": args.shared, "weights": "b_i = max(floor, rel |E_QM,i|) kcal/mol",
        "bands": {**dataclasses.asdict(bands), "origin": "POL-R1 §3.5 L1-L4 (proposed, Q6) unless "
                  "overridden on the command line"},
        "provenance": prov, "cases": cases, "refused": refused,
    }  # fmt: skip
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(doc, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")
    print(table(doc))
    print(f"wrote {args.out}")
    return 0


def table(doc: dict) -> str:
    """Text summary: weighted RMS / max |z| and the bands passed, per case and curve."""
    lines = []
    for c in doc["cases"]:
        head = f"{c['form']:13s} target {c['target']:3s} q_run {c['q_run_e']:<5g} {c['variant']}"
        cells = []
        for k, ev in c["curves"].items():
            passed = "".join(b[-1] if ev[b] else "-" for b in ("L1", "L2", "L3"))
            tag = "*" if ev["role"] == "held out" else ""
            cells.append(f"{k}{tag} {ev['weighted_rms']:.1f}/{ev['max_abs_z']:.1f} {passed}")
        l4s = " ".join(f"{x['pair']}:{'P' if x['pass'] else ('-' if x['pass'] is False else '.')}"
                       for x in c["L4"])  # fmt: skip
        lines.append(f"{head} | " + " | ".join(cells) + f" | L4 {l4s}")
    return "\n".join(lines)


def main(argv: Sequence[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    f = sub.add_parser("fit", help="fit forms to the radial curves and evaluate L1-L4")
    f.add_argument(
        "--package",
        type=Path,
        nargs="+",
        required=True,
        help="system package(s) holding Li⁺ and the partners (charges, LJ, topology)",
    )
    f.add_argument("--curves", type=Path, nargs="+", required=True, help="r1_li_scan_<SP>.json")
    f.add_argument("--form", nargs="+", choices=FORMS, required=True)
    f.add_argument(
        "--target",
        choices=TARGETS,
        required=True,
        help="i: E_QM at q_run; ii: E_QM − E_elec(full), run at q_run; iii: ±1 + C4",
    )
    f.add_argument("--q-li", type=float, nargs="+", required=True, help="Li⁺ run charge(s), e")
    f.add_argument("--variant", nargs="+", choices=("P", "S"), default=["P", "S"])
    f.add_argument("--shared", nargs="+", default=["EC", "EMC", "DMC"], help="curves of variant S")
    f.add_argument("--model", choices=("fixed-charge", "drude"), default="fixed-charge")
    f.add_argument("--r1-params", type=Path, help="POL-R1 parameter file (drude model)")
    f.add_argument(
        "--drude-exclusion",
        choices=("screened", "exclude"),
        default="screened",
        help="screened: spec 0.2.0's all-drude-pairs (default); exclude: literal SI",
    )
    f.add_argument(
        "--delta-knots",
        choices=("design", "all"),
        default="design",
        help="design: held-out δ points only checked; all: also used as knots",
    )
    f.add_argument(
        "--alpha-results",
        type=Path,
        default=HERE.parents[1] / "qm" / "results",
        help="r1_* results for the atomic α of the C4 forms",
    )
    f.add_argument("--band-floor", type=float, default=Bands.floor_kcalmol)
    f.add_argument("--band-rel", type=float, default=Bands.rel)
    f.add_argument("--l2-rms", type=float, default=Bands.l2_rms)
    f.add_argument("--l2-max", type=float, default=Bands.l2_max)
    f.add_argument("--l3", type=float, default=Bands.l3_angstrom, help="Å")
    f.add_argument("--l4", type=float, default=Bands.l4_kcalmol, help="kcal/mol")
    f.add_argument("--out", type=Path, required=True)
    c = sub.add_parser("clusters", help="Li⁺(EC)n(EMC)4−n against the L7 QM, with fitted terms")
    c.add_argument("--fit", type=Path, required=True, help="the JSON of a `fit` run")
    c.add_argument(
        "--package", type=Path, nargs="+", required=True, help="the fit's package(s) (hash-checked)"
    )
    c.add_argument("--curves", type=Path, nargs="+", required=True, help="the fit's EC, EMC curves")
    c.add_argument(
        "--cluster-packages",
        type=Path,
        required=True,
        help="folder with li_ec{n}_emc{4-n}.ucsys (tools/ffcheck/build_cluster_packages.sh)",
    )
    c.add_argument("--qm", type=Path, required=True, help="cluster_dft.py results (ωB97M-V)")
    c.add_argument("--q-li", type=float, nargs="+", required=True, help="run charges to report")
    c.add_argument("--alpha-results", type=Path, default=HERE.parents[1] / "qm" / "results")
    c.add_argument("--delta-knots", choices=("design", "all"), default="design")
    c.add_argument("--form", nargs="+", choices=FORMS, help="only these forms of the fit")
    c.add_argument("--variant", nargs="+", choices=("P", "S"), default=["P", "S"])
    c.add_argument(
        "--no-package-reference",
        dest="package_reference",
        action="store_false",
        help="leave out the package without a fitted term",
    )
    c.add_argument("--out", type=Path, required=True)
    args = ap.parse_args(argv)
    if args.cmd == "fit":
        return cmd_fit(args)
    if args.cmd == "clusters":
        args.model = "fixed-charge"
        args.form = args.form or sorted(
            {x["form"] for x in json.loads(args.fit.read_text())["cases"]}
        )
        return cmd_clusters(args)
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
