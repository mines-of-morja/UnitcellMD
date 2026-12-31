"""R0 and R1 against existing QM for neat EMC, DMC and EC: conformers, monomers, contact pairs, one liquid frame (README.md).

    tools/oracle/.venv/bin/python neat_checks.py conformers --out local/conformers.json
    tools/oracle/.venv/bin/python neat_checks.py monomers   --out local/monomers.json
    tools/oracle/.venv/bin/python neat_checks.py pairs  --runs RUNS --out local/pairs.json
    tools/oracle/.venv/bin/python neat_checks.py liquid --runs RUNS --out local/liquid.json
    tools/oracle/.venv/bin/python neat_checks.py report --local local --out result.json

`run.sh` builds the packages and runs all steps. RUNS holds the run folders of D3, set B and D2 (README, "Inputs"). QM comes from
files in git: tools/qm/results/r1_*.json and the result.json of D3 and set B. Nothing here reads a QM file of BW-3.

**The split of the induction (README §4).** `fixed_structure.py` calls E(Drude particles relaxed) − E(Drude particles on their cores)
"induction", and takes pair minus monomers. With d⁰ the displacements of each molecule alone, that number is the sum of
- `self_dipole` = E_pair(d⁰_A, d⁰_B) − E_A(d⁰_A) − E_B(d⁰_B) − (permanent Coulomb between A and B): the dipoles that each molecule
  already induces in itself, meeting the other molecule. First order, either sign. In SAPT's language it is electrostatics;
- `response` = E_pair(relaxed) − E_pair(d⁰_A, d⁰_B): never positive, because the relaxed state is the minimum over d. This is what
  SAPT calls induction.

Units: nm, kJ/mol, e (the spec's); QM ESP data in Å and hartree/e as stored.
"""

from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import sys
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from openmm import unit

STUDY = Path(__file__).resolve().parent
REPO = STUDY.parents[1]
for folder in ("tools/oracle", "tools/ffcheck", "tools/qm"):
    sys.path.insert(0, str(REPO / folder))
import fixed_structure as fs
import oracle
import pol_r1_common as prc


def _load(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


conf = _load("conformers_m1", REPO / "studies/2026-12-21_m1-conformers-qm/conformers.py")
d3 = _load("pairs_qm_d3", REPO / "studies/2026-12-21_m1-emc-pairs-qm/pairs_qm.py")

PACKAGES = STUDY / "local" / "packages"
D3_RESULT = REPO / "studies/2026-12-21_m1-emc-pairs-qm/result.json"
SETB_RESULT = REPO / "studies/2026-12-22_m1-dmc-ec-pairs/result.json"
M1_CONFORMERS = REPO / "studies/2026-12-21_m1-conformers-qm/result.json"
PAIR_FILES = {"EMC": "2026-12-21_m1-emc-pairs-qm/pairs.json", "DMC": "2026-12-22_m1-dmc-ec-pairs/pairs_dmc.json",
              "EC": "2026-12-22_m1-dmc-ec-pairs/pairs_ec.json"}  # fmt: skip
SPECIES = ("EMC", "DMC", "EC")
DRUDE_MODELS = ("r0", "r1")
SCF = 1e-4  # kJ mol⁻¹ nm⁻¹ on a Drude particle. Tighter than step 0's 1: the split is first order in the error of d⁰, the sum second
RESPONSE_TOLERANCE = 1e-6  # kJ/mol: numerical zero for "never positive" (README §4)
DEBYE_PER_E_NM = prc.DEBYE_PER_EBOHR * 10.0 / prc.BOHR_ANGSTROM
V_PER_NM = prc.E_CHARGE_C * prc.N_A / 1e3  # 1 V/nm in kJ mol⁻¹ e⁻¹ nm⁻¹
T_K = 298.15


# --- models ------------------------------------------------------------------------------------------------------


def cluster_document(doc: dict, species: str, n: int) -> dict:
    """`n` molecules of `species` with the package's parameters, no box."""
    n_at = len(doc["molecule_types"][species]["atoms"])
    return {**doc, "components": [{"molecule_type": species, "count": n}], "cell_nm": None, "atom_count": n * n_at,
            "periodicity": [False] * 3}  # fmt: skip


@dataclass
class Model:
    name: str
    species: str
    doc: dict
    one: fs.Evaluator
    two: fs.Evaluator

    @property
    def n_atoms(self) -> int:
        return self.one.top.n_atoms


def model_from_document(name: str, species: str, doc: dict) -> Model:
    ev = []
    for n in (1, 2):
        c = cluster_document(doc, species, n)
        ev.append(fs.Evaluator.make(oracle.topology_from_document(c, np.zeros((c["atom_count"], 3)))))
    return Model(name, species, doc, *ev)


def load_model(name: str, species: str, packages: Path = PACKAGES) -> Model:
    return model_from_document(name, species, fs.read_document(packages / f"{species.lower()}_{name}.ucsys"))


def model_sha256(doc: dict, species: str) -> str:
    """Hash of what makes the energies: the molecule type and the force field."""
    text = json.dumps([doc["molecule_types"][species], doc["forcefield"]], sort_keys=True)
    return hashlib.sha256(text.encode()).hexdigest()


# --- the split of the induction ----------------------------------------------------------------------------------


def electrostatics(ev: fs.Evaluator, x: np.ndarray, d: np.ndarray) -> float:
    """Electrostatic energy (springs included) with the Drude particles held at core + d."""
    assert ev.pol is not None
    ev.pol.setPositions(oracle.extended_positions(ev.top, x, d))
    e = ev.pol.getState(getEnergy=True, groups=set(fs.ELECTROSTATIC_GROUPS)).getPotentialEnergy()
    return float(e.value_in_unit(unit.kilojoule_per_mole))


def induction_split(system: fs.Evaluator, alone: fs.Evaluator, x: np.ndarray, cell: np.ndarray | None = None,
                    scf_tolerance: float = SCF) -> dict:  # fmt: skip
    """Intermolecular terms of a set of equal molecules (kJ/mol, whole system): permanent Coulomb, LJ, `induction` as
    fixed_structure.py defines it, and its two parts `self_dipole` and `response` (module docstring)."""
    n = alone.top.n_atoms
    mols = x.reshape(-1, n, 3)
    s = system.evaluate(x, cell, scf_tolerance=scf_tolerance)
    perm = {k: s["permanent"][k] for k in s["permanent"]}
    ind_alone, elec_alone, d0 = 0.0, 0.0, []
    for m in mols:
        r = alone.evaluate(m, scf_tolerance=min(scf_tolerance, SCF))
        for k, v in r["permanent"].items():
            perm[k] -= v
        if "scf" in r:
            ind_alone += r["induction"]
            elec_alone += r["permanent"]["coulomb"] + r["induction"]
            d0.append(r["displacement_nm"])
    out = {"coulomb": perm["coulomb"], "lj": perm["lj"] + perm["lj14"],
           "bonded_check": max(abs(perm[t]) for t in fs.BONDED)}  # fmt: skip
    if "scf" not in s:
        out.update(induction=0.0, self_dipole=0.0, response=0.0)
    else:
        frozen = electrostatics(system, x, np.vstack(d0))
        relaxed = s["permanent"]["coulomb"] + s["induction"]
        out["induction"] = s["induction"] - ind_alone
        out["self_dipole"] = frozen - elec_alone - perm["coulomb"]
        out["response"] = relaxed - frozen
    out["total"] = out["coulomb"] + out["lj"] + out["induction"]
    return out


# --- an independent NumPy model of spec §5.4 (no damping), with switches ---------------------------------------------


@dataclass
class SpecModel:
    """The electrostatics of system-package.md §5.4 for a cluster, written from the spec's site formula, independent of OpenMM.
    `intra_permanent=False` switches off the field of a molecule's own permanent charges at its own Drude particles (a diagnostic,
    not a model of ours). External: a uniform field (kJ mol⁻¹ e⁻¹ nm⁻¹) and point charges [(q, position)]."""

    top: oracle.Topology
    intra_permanent: bool = True
    field: np.ndarray | None = None
    charges: tuple = ()

    def __post_init__(self) -> None:
        t, dr = self.top, self.top.drude
        assert dr is not None and not dr.damped.any(), "the damped (Li+) terms are not implemented here"
        w = np.ones((t.n_atoms, t.n_atoms))
        np.fill_diagonal(w, 0.0)
        for i, j in t.excluded:
            w[i, j] = w[j, i] = 0.0
        for i, j in t.pairs14:
            w[i, j] = w[j, i] = t.scale_14_coulomb
        self.w = w
        same = t.molecule_index[:, None] == t.molecule_index[None, :]
        self.w_pd = (w if self.intra_permanent else np.where(same, 0.0, w))[:, dr.atom]
        self.w_dd = w[np.ix_(dr.atom, dr.atom)]
        self.off = ~np.eye(len(dr.atom), dtype=bool)
        a6 = dr.alpha_nm3 ** (1 / 6)
        self.s = 0.5 * (dr.thole_a[:, None] + dr.thole_a[None, :]) / (a6[:, None] * a6[None, :])

    def _dd(self, a: np.ndarray, b: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """φ = g/r between the sites a_k and b_l, and ∂φ/∂a (k, l, 3); zero for k = l."""
        v = a[:, None] - b[None]
        r = np.linalg.norm(v, axis=2)
        r[~self.off] = 1.0
        s, near = self.s, r < self.top.drude.thole_cutoff_nm
        ex = np.exp(-s * r)
        g = np.where(near, 1 - (1 + 0.5 * s * r) * ex, self.w_dd)
        dg = np.where(near, 0.5 * s * (1 + s * r) * ex, 0.0)
        phi, dphi = g / r * self.off, (dg / r - g / r**2) * self.off
        return phi, (dphi / r)[:, :, None] * v

    def energy_and_force(self, x: np.ndarray, d: np.ndarray) -> tuple[float, np.ndarray]:
        """Electrostatic energy with springs, and the forces on the Drude particles."""
        ke, dr, q = oracle.COULOMB_KJMOL_NM, self.top.drude, self.top.charges_e
        c, qd = x[dr.atom], dr.charge_e
        p = c + d
        r = np.linalg.norm(x[:, None] - x[None], axis=2)
        np.fill_diagonal(r, 1.0)
        e = 0.5 * ke * float((self.w * np.outer(q, q) / r).sum()) + 0.5 * float((dr.k_kjmol_nm2[:, None] * d**2).sum())
        f = -dr.k_kjmol_nm2[:, None] * d
        # permanent charge i with the dipole sites of k
        vp, vc = p[None] - x[:, None], c[None] - x[:, None]
        rp, rc = np.linalg.norm(vp, axis=2), np.linalg.norm(vc, axis=2)
        own = np.arange(len(x))[:, None] == dr.atom[None]
        rp, rc = np.where(own, 1.0, rp), np.where(own, 1.0, rc)
        qq = ke * self.w_pd * q[:, None] * qd[None]
        e += float((qq * (1 / rp - 1 / rc)).sum())
        f += ((qq / rp**3)[:, :, None] * vp).sum(axis=0)
        # dipole sites with dipole sites: D–D, c–c, D–c
        qk = ke * np.outer(qd, qd)
        pp, gp = self._dd(p, p)
        pc, gc = self._dd(p, c)
        cc, _ = self._dd(c, c)
        e += 0.5 * float((qk * (pp + cc)).sum()) - float((qk * pc).sum())
        f -= (qk[:, :, None] * (gp - gc)).sum(axis=1)
        if self.field is not None:
            e -= float(np.dot(self.field, (q[:, None] * x).sum(axis=0) + (qd[:, None] * d).sum(axis=0)))
            f += qd[:, None] * self.field
        for big, pos in self.charges:
            v = p - pos
            r1 = np.linalg.norm(v, axis=1)
            e += (
                ke
                * big
                * float(
                    (q / np.linalg.norm(x - pos, axis=1)).sum() + (qd / r1 - qd / np.linalg.norm(c - pos, axis=1)).sum()
                )
            )
            f += ke * big * (qd / r1**3)[:, None] * v
        return e, f

    def relax(self, x: np.ndarray, tolerance: float = 1e-7) -> tuple[float, np.ndarray]:
        """Plain fixed-point iteration d ← d + F/k (another scheme than the tool's Anderson mixing)."""
        d = np.zeros((len(self.top.drude.atom), 3))
        for _ in range(5000):
            e, f = self.energy_and_force(x, d)
            if np.sqrt((f**2).sum(axis=1)).max() < tolerance:
                return e, d
            d = d + f / self.top.drude.k_kjmol_nm2[:, None]
        raise fs.ScfError("the NumPy model did not converge")

    def permanent(self, x: np.ndarray) -> float:
        return self.energy_and_force(x, np.zeros((len(self.top.drude.atom), 3)))[0]


def pair_without_self_dipoles(m: Model, a: np.ndarray, b: np.ndarray) -> dict:
    """Diagnostic: the pair's induction if no molecule polarized itself (d⁰ = 0). It is then all response."""
    two = SpecModel(m.two.top, intra_permanent=False)
    one = SpecModel(m.one.top, intra_permanent=False)
    x = np.vstack([a, b])
    ind = two.relax(x)[0] - two.permanent(x)
    for y in (a, b):
        ind -= one.relax(y)[0] - one.permanent(y)
    return {"induction": ind}


def numpy_induction(m: Model, a: np.ndarray, b: np.ndarray) -> float:
    """Step 0's induction of a pair by the independent model: a check of the tool on the real parameters."""
    two, one, x = SpecModel(m.two.top), SpecModel(m.one.top), np.vstack([a, b])
    ind = two.relax(x)[0] - two.permanent(x)
    return ind - sum(one.relax(y)[0] - one.permanent(y) for y in (a, b))


# --- part 1: conformers ------------------------------------------------------------------------------------------


def split_terms(rec: dict) -> dict[str, float]:
    """Torsion, permanent Coulomb (with 1-4), induction, and everything else, of a gas-phase record."""
    p = rec["permanent"]
    return {"torsion": p["dihedral"], "coulomb": p["coulomb"], "induction": rec["induction"],
            "rest": rec["E"] - p["dihedral"] - p["coulomb"] - rec["induction"]}  # fmt: skip


def conformers(name: str, species: str) -> dict:
    """studies/2026-12-21_m1-conformers-qm's comparison, Drude particles relaxed (README §3)."""
    doc = fs.read_document(PACKAGES / f"{species.lower()}_{name}.ucsys")
    top = fs.single_molecule(doc)
    qm = json.loads((REPO / f"tools/qm/results/r1_minima_{species}.json").read_text())
    atoms = doc["molecule_types"][species]["atoms"]
    if [a["name"] for a in atoms] != qm["names"] or [a["element"] for a in atoms] != qm["elements"]:
        raise ValueError(f"{species}: atom order of the package differs from the QM file")
    torsions = conf.heavy_torsions([(b[0], b[1]) for b in top.bonds], qm["elements"])
    rows = {}
    for c in qm["unique"]:
        q = qm["conformers"][c]
        start = np.array(q["opt"]["xyz_angstrom"], dtype=float) / 10.0
        rec = fs.gas_phase(top, start, minimize=True, scf_tolerance=SCF, minimizer_tolerance=conf.MINIMIZER_TOLERANCE)[
            "minimized"
        ]
        end = np.array(rec["positions_nm"])
        moved = max(conf.angle_change(conf.dihedral_deg(start, *t), conf.dihedral_deg(end, *t)) for t in torsions)
        rows[c] = {"E": rec["E"], "terms": split_terms(rec), "moved": moved, "qm": q["desc"]["energy_hartree"] * conf.HARTREE_KJMOL,
                   "qm_svp": q["opt"]["energy_hartree"] * conf.HARTREE_KJMOL}  # fmt: skip
    ref = rows[qm["lowest"]]
    out = {}
    for c, r in rows.items():
        gap, gap_qm = r["E"] - ref["E"], r["qm"] - ref["qm"]
        out[c] = {"gap_model_kjmol": gap, "gap_m062x_atz_kjmol": gap_qm, "gap_b3lypd3_svp_kjmol": r["qm_svp"] - ref["qm_svp"],
                  "model_minus_qm_kjmol": gap - gap_qm, "max_torsion_change_deg": r["moved"], "kept": r["moved"] <= conf.LOST_DEG,
                  "gap_terms_kjmol": {k: v - ref["terms"][k] for k, v in r["terms"].items()}}  # fmt: skip
    ok = all(r["kept"] and abs(r["model_minus_qm_kjmol"]) <= conf.LIMIT_KJMOL for r in out.values())
    return {
        "reference": qm["lowest"],
        "conformers": out,
        "reading": "A" if ok else "B",
        "model_sha256": model_sha256(doc, species),
    }


# --- monomers: does a molecule with its self-induced dipoles still look like the QM molecule? ---------------------------


def site_charges(top: oracle.Topology, x: np.ndarray, d: np.ndarray | None) -> tuple[np.ndarray, np.ndarray]:
    """Positions (nm) and charges of the charge distribution: q′ alone (d None), or q′ with the Drude dipoles at d."""
    if d is None:
        return x, top.charges_e
    q = top.charges_e.astype(float).copy()
    q[top.drude.atom] -= top.drude.charge_e
    return oracle.extended_positions(top, x, d), np.concatenate([q, top.drude.charge_e])


def dipole_debye(x: np.ndarray, q: np.ndarray) -> np.ndarray:
    return (q[:, None] * x).sum(axis=0) * DEBYE_PER_E_NM


def esp_compare(top: oracle.Topology, x: np.ndarray, d: np.ndarray | None, esp: dict) -> dict[str, float]:
    """RMS error (hartree/e) on the QM ESP points of the charge fit, relative to the RMS of the QM ESP, and the best factor
    (model ESP = factor · QM ESP, least squares)."""
    xs, q = site_charges(top, x, d)
    pts, v = np.array(esp["points_angstrom"]), np.array(esp["esp_au"])
    (design,) = prc._design([xs * 10.0], [pts])
    mine = design @ q
    return {"rms_au": float(np.sqrt(np.mean((mine - v) ** 2))), "relative": float(np.sqrt(np.mean((mine - v) ** 2) / np.mean(v**2))),
            "factor": float(mine @ v / (v @ v))}  # fmt: skip


def self_dipole_rule(r: dict) -> str:
    """README §4, by sign only: a defect if the molecule's self-dipoles make both the ESP error (every minimum the charges were
    fitted to) and the RMS dipole error over the snapshots larger."""
    esp = [
        r["minima"][c]["esp_with_self_dipoles"]["rms_au"] > r["minima"][c]["esp_permanent"]["rms_au"]
        for c in r["fitted_to"]
    ]
    mu = r["snapshot_dipole_rms_error_with_self_dipoles_D"] > r["snapshot_dipole_rms_error_permanent_D"]
    return "defect of the parametrization" if all(esp) and mu else "no defect by this rule"


def field_checks(top: oracle.Topology, x: np.ndarray, strength: float = V_PER_NM) -> dict:
    """One molecule in a uniform field of ±1 V/nm along x, y, z: its induction by step 0's definition and by the response
    (NumPy model, tested against OpenMM), with −½ E·A·E for the model's own molecular polarizability A."""
    free = SpecModel(top)
    e0, d0 = free.relax(x)
    ind0 = e0 - free.permanent(x)
    rows = []
    for axis in range(3):
        for sign in (1, -1):
            f = np.zeros(3)
            f[axis] = sign * strength
            sm = SpecModel(top, field=f)
            e, _ = sm.relax(x)
            rows.append({"axis": "xyz"[axis], "sign": sign, "step0_definition": e - sm.permanent(x) - ind0,
                         "response": e - sm.energy_and_force(x, d0)[0],
                         "minus_mu0_E": -float(f @ (top.drude.charge_e[:, None] * d0).sum(axis=0))})  # fmt: skip
    return {"field_V_per_nm": strength / V_PER_NM, "self_induction_kjmol": ind0, "rows": rows}


def monomers(name: str, species: str) -> dict:
    """ESP and dipole of the molecule alone, with q′ only and with the dipoles it induces in itself, against QM (README §4)."""
    doc = fs.read_document(PACKAGES / f"{species.lower()}_{name}.ucsys")
    top = fs.single_molecule(doc)
    ev = fs.Evaluator.make(top)
    res = REPO / "tools/qm/results"
    minima = json.loads((res / f"r1_minima_{species}.json").read_text())
    snaps = json.loads((res / f"r1_snapshots_{species}.json").read_text())
    out: dict = {"fitted_to": list(CHARGE_FIT.get(species, (minima["lowest"],))), "minima": {}, "snapshots": []}
    for c in minima["unique"]:
        q = minima["conformers"][c]
        x = np.array(q["esp"]["xyz_angstrom"]) / 10.0
        r = ev.evaluate(x, scf_tolerance=SCF)
        d = r["displacement_nm"]
        esp = q["esp"]["sets"]["mk"]
        out["minima"][c] = {"esp_permanent": esp_compare(top, x, None, esp), "esp_with_self_dipoles": esp_compare(top, x, d, esp),
                            "self_induction_kjmol": r["induction"], **dipoles(ev, top, q["desc"])}  # fmt: skip
    for s in snaps["snapshots"].values():
        out["snapshots"].append(dipoles(ev, top, s["desc"]))
    for key in ("permanent", "with_self_dipoles"):
        err = [np.linalg.norm(np.subtract(s[f"mu_{key}_D"], s["mu_qm_D"])) for s in out["snapshots"]]
        out[f"snapshot_dipole_rms_error_{key}_D"] = float(np.sqrt(np.mean(np.square(err))))
        out[f"snapshot_dipole_mean_{key}_D"] = float(
            np.mean([np.linalg.norm(s[f"mu_{key}_D"]) for s in out["snapshots"]])
        )
    out["snapshot_dipole_mean_qm_D"] = float(np.mean([np.linalg.norm(s["mu_qm_D"]) for s in out["snapshots"]]))
    low = np.array(minima["conformers"][minima["lowest"]]["opt"]["xyz_angstrom"]) / 10.0
    out["field"] = field_checks(top, low)
    return out


CHARGE_FIT = {"EMC": ("cc-g", "cc-t")}  # pol_r1_params.py CHARGE_CONFORMERS; the others: the lowest minimum


def dipoles(ev: fs.Evaluator, top: oracle.Topology, desc: dict) -> dict:
    """Dipole vectors (D) at the geometry of a QM descriptor row (neutral molecules: no origin dependence)."""
    x = np.array(desc["xyz_com_angstrom"]) / 10.0
    d = ev.evaluate(x, scf_tolerance=SCF)["displacement_nm"]
    return {"mu_qm_D": (np.array(desc["dipole_au"]) * prc.DEBYE_PER_EBOHR).tolist(),
            "mu_permanent_D": dipole_debye(*site_charges(top, x, None)).tolist(),
            "mu_with_self_dipoles_D": dipole_debye(*site_charges(top, x, d)).tolist()}  # fmt: skip


# --- part 2: pairs -----------------------------------------------------------------------------------------------


def check_pair_order(
    top: oracle.Topology, x: np.ndarray, elements: list[str], doc: dict, species: str, tag: str
) -> None:
    """The pair's atoms are in the package's order: same elements, and exactly the package's bonds are bond-long (< 0.17 nm).
    H–H pairs are left out: in a methyl group of the liquid they come closer than that without a bond."""
    if [a["element"] for a in doc["molecule_types"][species]["atoms"]] != elements:
        raise ValueError(f"{tag}: elements differ from the package's {species}")
    r = np.linalg.norm(x[:, None] - x[None], axis=2)
    close = {
        (int(i), int(j))
        for i, j in zip(*np.nonzero(r < 0.17), strict=True)
        if i < j and not elements[i] == elements[j] == "H"
    }
    if close != {(min(b[0], b[1]), max(b[0], b[1])) for b in top.bonds}:
        raise ValueError(f"{tag}: the bonds of the geometry are not the package's")


def pair_rows(m: Model, pairs: list[dict]) -> list[dict]:
    rows = []
    for p in pairs:
        a, b = np.array(p["a_nm"]), np.array(p["b_nm"])
        for y in (a, b):
            check_pair_order(m.one.top, y, p["elements"], m.doc, m.species, p["id"])
        row = {"id": p["id"], **induction_split(m.two, m.one, np.vstack([a, b]))}
        if m.one.top.drude is not None:
            ind = pair_without_self_dipoles(m, a, b)["induction"]
            row["no_self_dipoles"] = {"induction": ind, "total": row["coulomb"] + row["lj"] + ind}
            row["numpy_induction_difference"] = numpy_induction(m, a, b) - row["induction"]
        rows.append(row)
    return rows


def qm_pairs(species: str) -> dict[str, dict]:
    """SAPT2+/aug-cc-pVDZ per pair (kJ/mol) and M1's energies, from the committed results of D3 and set B."""
    if species == "EMC":
        doc = json.loads(D3_RESULT.read_text())
    else:
        doc = json.loads(SETB_RESULT.read_text())["readings"][species.lower()]
    if doc["n"] != d3.N_PAIRS or doc["level"] != d3.READING_LEVEL[0]:
        raise ValueError(f"{species}: {doc['n']} pairs at {doc['level']}")
    return {r["id"]: r for r in doc["pairs"]}


def ratio_reading(model: np.ndarray, qm: np.ndarray, name: str) -> dict:
    """D3's rule (its README §4), by D3's own functions: ρ = Σ E_FF / Σ E_SAPT, SE from the per-pair differences."""
    mean, se = d3.mean_se(model - qm)
    rho, se_rho = float(model.sum() / qm.sum()), se / abs(float(qm.mean()))
    return {"model_mean": float(model.mean()), "sapt_mean": float(qm.mean()), "difference": [mean, se], "rho": rho, "se_rho": se_rho,
            "band": max(2 * se_rho, d3.SAPT2P_BAND), "reading": d3.reading(rho, se_rho).replace("M1", name.upper()),
            "model_stronger_in": int((model < qm).sum()), "n": len(qm)}  # fmt: skip


PARTS = {  # model part(s) against SAPT part(s); the first three are the comparison the task names, the last three SAPT's own split
    "permanent_vs_elst": (("coulomb",), ("elst",)),
    "induction_step0_vs_ind": (("induction",), ("ind",)),
    "lj_vs_exch_disp": (("lj",), ("exch", "disp")),
    "permanent_and_self_dipoles_vs_elst": (("coulomb", "self_dipole"), ("elst",)),
    "response_vs_ind": (("response",), ("ind",)),
    "electrostatics_vs_elst_ind": (("coulomb", "induction"), ("elst", "ind")),
}


def judge_pairs(name: str, rows: list[dict], qm: dict[str, dict]) -> dict:
    if sorted(r["id"] for r in rows) != sorted(qm):
        raise ValueError(f"{name}: the pairs are not the QM's")

    def col(keys) -> np.ndarray:
        return np.array([sum(r[k] for k in keys) for r in rows])

    def ref(keys) -> np.ndarray:
        return np.array([sum(qm[r["id"]]["qm"][k] for k in keys) for r in rows])

    out = {"total": ratio_reading(col(("total",)), ref(("total",)), name), "parts": {}}
    for tag, (mine, theirs) in PARTS.items():
        m, q = col(mine), ref(theirs)
        mean, se = d3.mean_se(m - q)
        out["parts"][tag] = {"model_mean": float(m.mean()), "sapt_mean": float(q.mean()), "difference": [mean, se],
                             "sum_ratio": float(m.sum() / q.sum())}  # fmt: skip
    for k in ("self_dipole", "response", "induction"):
        v = col((k,))
        out[k] = {"mean": float(v.mean()), "se": d3.mean_se(v)[1], "min": float(v.min()), "max": float(v.max()),
                  "positive_in": int((v > 0).sum())}  # fmt: skip
    if "no_self_dipoles" in rows[0]:
        t = np.array([r["no_self_dipoles"]["total"] for r in rows])
        r_ = ratio_reading(t, ref(("total",)), name)
        out["no_self_dipoles"] = {k: v for k, v in r_.items() if k != "reading"}  # a diagnostic: no reading
        out["no_self_dipoles"]["induction_mean"] = float(np.mean([r["no_self_dipoles"]["induction"] for r in rows]))
    return out


# --- one liquid frame --------------------------------------------------------------------------------------------

LIQUID = {"EMC": ("2026-12-21_m1-emc-cohesion-terms/frames/emc_s1a.npz", None),
          "DMC": (None, REPO / "studies/2026-12-23_cohesion-step0/local/frames/dmc_pure_T25C.npz")}  # fmt: skip
CUTOFF_NM, EWALD = 1.4, 1e-5  # cohesion step 0's settings for EMC and DMC


def liquid_frame(name: str, species: str, npz: Path, frame: int = 0) -> dict:
    """Per molecule, on one stored M1 frame: step 0's terms and the split of its induction."""
    doc = fs.read_document(PACKAGES / f"{species.lower()}_{name}.ucsys")
    data = np.load(npz)
    x, cell = np.asarray(data["positions_nm"][frame], dtype=float), np.asarray(data["boxes_nm"][frame], dtype=float)
    n_at = len(doc["molecule_types"][species]["atoms"])
    n_mol = len(x) // n_at
    big = {**doc, "components": [{"molecule_type": species, "count": n_mol}], "atom_count": len(x), "cell_nm": cell.tolist(),
           "periodicity": [True] * 3}  # fmt: skip
    top = oracle.topology_from_document(big, x)
    system = fs.Evaluator.make(top, cutoff_nm=CUTOFF_NM, ewald_tolerance=EWALD, scf_platform="CPU")
    alone = fs.Evaluator.make(fs.single_molecule(doc, species))
    r = induction_split(system, alone, x, cell, scf_tolerance=fs.SCF_TOLERANCE)
    r["lj"] += oracle.lj_tail_energy(top, CUTOFF_NM, cell)
    r["total"] = r["coulomb"] + r["lj"] + r["induction"]
    out = {k: v / n_mol for k, v in r.items() if k != "bonded_check"}
    return {
        **out,
        "bonded_check": r["bonded_check"],
        "n_molecules": n_mol,
        "frame": frame,
        "time_ps": float(data["times_ps"][frame]),
    }


def contact_partners(species: str, npz: Path, elements: list[str], stride: int = 5) -> float:
    """Mean number of molecules whose closest heavy atom lies within D3's 0.40 nm (minimum image, orthorhombic box)."""
    data = np.load(npz)
    heavy = np.array([e != "H" for e in elements])
    counts = []
    for f in range(0, len(data["times_ps"]), stride):
        box = np.diag(np.asarray(data["boxes_nm"][f], dtype=float))
        mol = np.asarray(data["positions_nm"][f], dtype=float).reshape(-1, len(elements), 3)[:, heavy]
        n = 0
        for i in range(len(mol) - 1):
            v = mol[i][None, :, None] - mol[i + 1 :][:, None]
            v -= box * np.round(v / box)
            n += int(((v**2).sum(-1).reshape(len(v), -1).min(1) < d3.CONTACT_NM**2).sum())
        counts.append(2 * n / len(mol))
    return float(np.mean(counts))


# --- part 3: the backward table ----------------------------------------------------------------------------------


def conformer_mean_energy(gaps: dict[str, float], degeneracy: dict[str, int], t_k: float = T_K) -> float:
    """⟨ΔE⟩ over the minima (kJ/mol), Boltzmann weights with the number of equivalent copies of each minimum."""
    rt = prc.K_B_J_K * prc.N_A / 1e3 * t_k
    e = np.array(list(gaps.values()))
    w = np.array([degeneracy[c] for c in gaps]) * np.exp(-(e - e.min()) / rt)
    return float((w * e).sum() / w.sum())


# copies of each minimum by symmetry: gauche forms come as +g and −g; DMC's two sides are equivalent
DEGENERACY = {"EMC": {"cc-g": 2, "cc-t": 1, "ct-methyl-trans-t": 1, "ct-methyl-trans-g": 2, "tc-ethyl-trans-t": 1,
                      "tc-ethyl-trans-g": 2}, "DMC": {"cis-cis": 1, "cis-trans": 2}}  # fmt: skip


def backward(species: str, name: str, step0: dict, pairs: dict, liquid: dict, conf_: dict) -> dict:
    """README §5: the gap in ΔH_vap at fixed structure and what each tested link explains, kJ/mol per molecule. Positive share:
    the link makes the model too cohesive."""
    s0 = step0["species"][species]
    gap = s0["step_0b"][name]["minus_target"]
    half = 0.5 * liquid["contact_partners"][species]

    def share(diff) -> list[float]:
        return [-half * diff[0], half * diff[1]]

    j = pairs[species][name]
    gaps = {c: r["gap_model_kjmol"] for c, r in conf_[species][name]["conformers"].items()}
    gaps_qm = {c: r["gap_m062x_atz_kjmol"] for c, r in conf_[species][name]["conformers"].items()}
    deg = DEGENERACY[species]
    pairs_share = share(j["total"]["difference"])
    return {
        "gap": gap, "gap_without_the_pairs_share": [gap - pairs_share[0], pairs_share[1]], "target": s0["target"]["value"], "dh_vap_model": s0["step_0b"][name]["dh_vap_fixed_structure"],
        "contact_pairs_per_molecule": half,
        "pairs": pairs_share,
        "pairs_level_error": half * 0.08 * abs(j["total"]["sapt_mean"]),
        "of_which_electrostatics": share(j["parts"]["permanent_and_self_dipoles_vs_elst"]["difference"]),
        "of_which_induction": share(j["parts"]["response_vs_ind"]["difference"]),
        "of_which_lj_vs_exch_disp": share(j["parts"]["lj_vs_exch_disp"]["difference"]),
        "self_dipoles_in_the_liquid": -liquid["frames"][species][name]["self_dipole"],
        "response_in_the_liquid": -liquid["frames"][species][name]["response"],
        "conformers_gas_side": conformer_mean_energy(gaps, deg) - conformer_mean_energy(gaps_qm, deg),
    }  # fmt: skip


# --- command line ------------------------------------------------------------------------------------------------


def dump(path: Path, data) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(data, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")


def step0_result() -> dict:
    """Cohesion step 0's result: from the tree once PR #186 is merged, else the copy run.sh takes from its branch."""
    for p in (REPO / "studies/2026-12-23_cohesion-step0/result.json", STUDY / "local/step0_result.json"):
        if p.exists():
            return json.loads(p.read_text())
    raise SystemExit("no result.json of cohesion step 0 (run.sh step 3)")


def report(local: Path) -> dict:
    raw = {k: json.loads((local / f"{k}.json").read_text()) for k in ("conformers", "monomers", "pairs", "liquid")}
    judged = {
        sp: {m: judge_pairs(m, rows, qm_pairs(sp)) for m, rows in by.items()} for sp, by in raw["pairs"]["rows"].items()
    }
    drude_rows = [r for by in raw["pairs"]["rows"].values() for m in DRUDE_MODELS for r in by[m]]
    worst = max(r["response"] for r in drude_rows)
    field = max(r["response"] for by in raw["monomers"].values() for m in by.values() for r in m["field"]["rows"])
    step0 = step0_result()
    return {
        "study": STUDY.name, "conformers": raw["conformers"], "pairs": judged, "pair_rows": raw["pairs"]["rows"],
        "pair_files_sha256": raw["pairs"]["files_sha256"], "model_sha256": raw["pairs"]["model_sha256"],
        "monomers": raw["monomers"], "liquid": raw["liquid"],
        "largest_numpy_difference": max(abs(r["numpy_induction_difference"]) for r in drude_rows),
        "largest_induction_without_self_dipoles": max(r["no_self_dipoles"]["induction"] for r in drude_rows),
        "self_dipoles": {sp: {m: self_dipole_rule(r) for m, r in by.items()} for sp, by in raw["monomers"].items()},
        "response_never_positive": {"largest_in_pairs": worst, "largest_in_fields": field, "tolerance": RESPONSE_TOLERANCE,
                                    "reading": "definition" if max(worst, field) <= RESPONSE_TOLERANCE else "defect"},
        "backward": {sp: {m: backward(sp, m, step0, judged, raw["liquid"], raw["conformers"]) for m in DRUDE_MODELS}
                     for sp in ("EMC", "DMC")},
        "openmm": oracle.mm.version.version,
    }  # fmt: skip


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    for cmd in ("conformers", "monomers", "pairs", "liquid", "report"):
        p = sub.add_parser(cmd)
        p.add_argument("--out", type=Path, required=True)
        if cmd in ("pairs", "liquid"):
            p.add_argument("--runs", type=Path, required=True)
        if cmd == "report":
            p.add_argument("--local", type=Path, default=STUDY / "local")
    a = ap.parse_args()
    if a.cmd == "conformers":
        res: dict = {sp: {m: conformers(m, sp) for m in ("m1", *DRUDE_MODELS)} for sp in ("EMC", "DMC")}
    elif a.cmd == "monomers":
        res = {sp: {m: monomers(m, sp) for m in DRUDE_MODELS} for sp in SPECIES}
    elif a.cmd == "pairs":
        res = {"rows": {}, "files_sha256": {}, "model_sha256": {}}
        for sp in SPECIES:
            f = a.runs / PAIR_FILES[sp]
            res["files_sha256"][sp] = hashlib.sha256(f.read_bytes()).hexdigest()
            res["rows"][sp], res["model_sha256"][sp] = {}, {}
            for m in (*(("m1",) if sp != "EC" else ()), *DRUDE_MODELS):
                model = load_model(m, sp)
                res["rows"][sp][m] = pair_rows(model, json.loads(f.read_text()))
                res["model_sha256"][sp][m] = model_sha256(model.doc, sp)
    elif a.cmd == "liquid":
        res = {"frames": {}, "contact_partners": {}}
        for sp, (in_runs, in_repo) in LIQUID.items():
            npz = in_repo or a.runs / in_runs
            el = json.loads((REPO / f"tools/qm/results/r1_minima_{sp}.json").read_text())["elements"]
            res["contact_partners"][sp] = contact_partners(sp, npz, el)
            res["frames"][sp] = {m: liquid_frame(m, sp, npz) for m in DRUDE_MODELS}
    else:
        res = report(a.local)
    dump(a.out, res)
    print(f"wrote {a.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
