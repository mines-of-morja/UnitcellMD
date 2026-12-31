"""R1's q′ fitted again with the self-induced dipoles inside the RESP fit: a candidate, judged by QM only (README.md).

    tools/oracle/.venv/bin/python refit.py fit        --params local/r1_params.json --candidate local/r1c_params.json --out local/fit.json
    tools/oracle/.venv/bin/python refit.py limits     --out local/limits.json
    tools/oracle/.venv/bin/python refit.py monomers   --out local/monomers.json
    tools/oracle/.venv/bin/python refit.py conformers --out local/conformers.json
    tools/oracle/.venv/bin/python refit.py pairs --runs RUNS --out local/pairs.json
    tools/oracle/.venv/bin/python refit.py report --local local --out result.json

`run.sh` builds the one-molecule packages (`r1`: R1 as it is; `r1c`: the candidate) and runs the steps in this order. `fit` needs the
`r1` packages (α, Thole's a, the springs, exclusions and 1-4 pairs come from there), the other steps both.

**The fit.** The point dipoles that q′ induce in their own molecule are μ = M q′ (`dipole_map`). So the model's potential at the QM points
is (D + Y M) q′, and RESP runs on that design matrix (`pol_r1_common.resp_two_stage`, otherwise unchanged).
**The judgement** uses the engine's Drude particles, relaxed by OpenMM, through the code of the study before (`neat_checks.py`).

Nothing here computes or estimates a quantity that is compared with experiment (README §1).

Units: nm, kJ/mol, e; inside the fit bohr and hartree/e; QM ESP data in Å and hartree/e as stored.
"""

from __future__ import annotations

import argparse
import dataclasses
import hashlib
import json
import sys
from pathlib import Path

import numpy as np

STUDY = Path(__file__).resolve().parent
REPO = STUDY.parents[1]
BEFORE = REPO / "studies/2026-12-31_r1-conformers-pairs"
sys.path.insert(0, str(BEFORE))
import neat_checks as nc

sys.path.insert(0, str(REPO / "tools/qm"))
import pol_r1_common as prc
import pol_r1_params as prp

LOCAL = STUDY / "local"
nc.PACKAGES = LOCAL / "packages"  # conformers() and monomers() of neat_checks read their packages from there
RESULTS = REPO / "tools/qm/results"
FITTED = ("EC", "DMC", "EMC", "VC", "PF6")
SOLVENTS = ("EC", "DMC", "EMC", "VC")
PAIRS = ("EMC", "DMC", "EC")
MODELS = ("r1", "r1c")
BOHR_PER_NM = 10.0 / prc.BOHR_ANGSTROM


# --- the potential of charges and the dipoles they induce in their own molecule ----------------------------------------


def dipole_map(top, x: np.ndarray, keep=None) -> np.ndarray:
    """M (3n_D, n): the point dipoles (e·bohr) that unit charges at the atoms induce in the Drude sites of their own molecule, at x
    (nm). The rules are the engine's (spec §5.4): permanent charge on a Drude site with the pair's Coulomb weight, dipole on dipole
    screened by S(r) for every pair, bonded ones too. α = k_e q_D²/k, from the package's own charge and spring.
    `keep` (weights → bool) leaves out part of the charge–dipole pairs, for the diagnostic of README §6.4 only."""
    sm, dr = nc.SpecModel(top), top.drude
    w = sm.w_pd if keep is None else np.where(keep(sm.w_pd), sm.w_pd, 0.0)
    alpha = nc.oracle.COULOMB_KJMOL_NM * dr.charge_e**2 / dr.k_kjmol_nm2 * BOHR_PER_NM**3
    r_all, s = x * BOHR_PER_NM, sm.s / BOHR_PER_NM
    c, nd = r_all[dr.atom], len(dr.atom)
    v = c[:, None] - r_all[None]  # from charge i to site k
    r = np.linalg.norm(v, axis=2)
    r[np.arange(nd), dr.atom] = 1.0  # a charge does not act on its own Drude particle: its weight is 0
    field = (w.T / r**3)[:, :, None] * v  # (k, i, 3): Σ_i w_ik q_i r/r³
    a = np.zeros((nd, 3, nd, 3))
    for k in range(nd):
        a[k, :, k, :] = np.eye(3) / alpha[k]
        for m in range(nd):
            if m == k:
                continue
            u = c[k] - c[m]
            d = np.linalg.norm(u)
            if d >= dr.thole_cutoff_nm * BOHR_PER_NM:
                raise ValueError("a molecule longer than the Thole cutoff is not implemented")
            sr, ex = s[k, m] * d, np.exp(-s[k, m] * d)
            # φ = [1 − (1 + sr/2) e^(−sr)]/r and its first two derivatives; T = ∇∇φ
            g, g1, g2 = 1 - (1 + 0.5 * sr) * ex, 0.5 * s[k, m] * (1 + sr) * ex, -0.5 * s[k, m] ** 2 * sr * ex
            p1 = g1 / d - g / d**2
            p2 = g2 / d - 2 * g1 / d**2 + 2 * g / d**3
            a[k, :, m, :] = -(p1 / d * np.eye(3) + (p2 - p1 / d) * np.outer(u, u) / d**2)
    b = field.transpose(0, 2, 1).reshape(3 * nd, -1)
    return np.linalg.solve(a.reshape(3 * nd, 3 * nd), b)


def design(top, x: np.ndarray, pts_angstrom: np.ndarray, self_dipoles: bool = True, keep=None) -> np.ndarray:
    """Potential (hartree/e) at the points per unit q′: D of the charges, plus Y M of the dipoles they induce in the molecule."""
    (d,) = prc._design([x * 10.0], [pts_angstrom])
    if not self_dipoles or top.drude is None:
        return d
    v = (np.asarray(pts_angstrom) / prc.BOHR_ANGSTROM)[:, None] - (x * BOHR_PER_NM)[top.drude.atom][None]
    y = v / np.linalg.norm(v, axis=2)[:, :, None] ** 3
    return d + y.reshape(len(d), -1) @ dipole_map(top, x, keep)


def engine_potential(top, q: np.ndarray, x: np.ndarray, pts_angstrom: np.ndarray) -> np.ndarray:
    """Potential of the charges q and of the relaxed Drude particles as finite charges (the independent model of spec §5.4)."""
    t = dataclasses.replace(top, charges_e=np.asarray(q, float))
    _, disp = nc.SpecModel(t).relax(x)
    xs, qs = nc.site_charges(t, x, disp)
    (d,) = prc._design([xs * 10.0], [pts_angstrom])
    return d @ qs


# --- the fit -----------------------------------------------------------------------------------------------------


@dataclasses.dataclass
class Data:
    """What R1's RESP fit of a species used (pol_r1_params.py): geometries (nm), points (Å), QM ESP (hartree/e)."""

    species: str
    elements: list
    bonds: list
    charge: int
    conformers: list
    x: list
    pts: list
    esp: list
    restrained: bool

    def only(self, names) -> Data:
        k = [self.conformers.index(n) for n in names]
        return dataclasses.replace(
            self, conformers=list(names), **{f: [getattr(self, f)[i] for i in k] for f in ("x", "pts", "esp")}
        )

    def half(self, which: int) -> Data:
        """Every second point of each conformer."""
        return dataclasses.replace(self, pts=[p[which::2] for p in self.pts], esp=[v[which::2] for v in self.esp])


def load_data(species: str, names: list[str] | None = None) -> Data:
    m = json.loads((RESULTS / f"r1_minima_{species}.json").read_text())
    names = names or prp.charge_conformers(species, m)
    esp = [m["conformers"][n]["esp"] for n in names]
    use = "mk" if all("mk" in e["sets"] for e in esp) else "mantina2009"
    return Data(species, m["elements"], m["bonds"], m["charge"], list(names),
                [np.array(e["xyz_angstrom"]) / 10.0 for e in esp], [np.array(e["sets"][use]["points_angstrom"]) for e in esp],
                [np.array(e["sets"][use]["esp_au"]) for e in esp], species not in prp.UNRESTRAINED)  # fmt: skip


def resp(
    data: Data, top, self_dipoles: bool = True, restrained: bool | None = None, target: list | None = None
) -> dict:
    """R1's two-stage RESP on these data, with or without the self-dipoles in the potential."""
    rows = [design(top, x, p, self_dipoles) for x, p in zip(data.x, data.pts, strict=True)]
    return prc.resp_two_stage(data.elements, data.bonds, [x * 10.0 for x in data.x], data.pts, target or data.esp, data.charge,
                              data.restrained if restrained is None else restrained, design=rows)  # fmt: skip


def conditioning(rows: list[np.ndarray], classes: list[int]) -> dict:
    """The normal matrix without restraint on the directions that keep Σq and the equivalences: its condition number, and the unit
    charge change that it determines least."""
    n = len(classes)
    t = np.array([[float(classes[i] == k) for k in sorted(set(classes))] for i in range(n)])
    t = t / np.linalg.norm(t, axis=0)
    ones = t.sum(axis=0) / np.linalg.norm(t.sum(axis=0))
    u, _, _ = np.linalg.svd(ones[:, None])
    basis = t @ u[:, 1:]  # orthonormal: equal within a class, Σq = 0
    if basis.shape[1] == 0:
        return {"free_directions": 0}
    w, vec = np.linalg.eigh(basis.T @ sum(r.T @ r for r in rows) @ basis)
    soft = basis @ vec[:, 0]
    # RMS change of the potential (hartree/e) on the points for a unit step along the softest and the stiffest direction
    points = sum(len(r) for r in rows)
    return {"free_directions": len(w), "condition_number": float(w[-1] / w[0]), "softest_rms_au_per_e": float(np.sqrt(w[0] / points)),
            "stiffest_rms_au_per_e": float(np.sqrt(w[-1] / points)), "softest_direction": soft.tolist()}  # fmt: skip


def largest(a, b) -> float:
    return float(np.max(np.abs(np.asarray(a) - np.asarray(b))))


def fit_species(species: str, stored: list[float], top) -> dict:
    data = load_data(species)
    out: dict = {
        "conformers": data.conformers,
        "restrained": data.restrained,
        "q_r1": stored,
        "elements": data.elements,
    }
    kinds = {"r1": False, "r1c": True}
    fits = {k: resp(data, top, s) for k, s in kinds.items()}
    classes = fits["r1"]["classes"]
    rounded = {k: prc.round_charges(f["charges"], classes, data.charge) for k, f in fits.items()}
    if largest(rounded["r1"], stored) > 0:
        raise SystemExit(f"{species}: this code does not give back R1's stored q′ when the self-dipoles are off")
    q = rounded["r1c"]
    out["q_candidate"], out["classes"] = q, classes
    out["refit_moves_e"] = largest(q, stored)
    for k, s in kinds.items():
        rows = [design(top, x, p, s) for x, p in zip(data.x, data.pts, strict=True)]
        halves = [resp(data.half(h), top, s)["charges"] for h in (0, 1)]
        out[k] = {"largest_q": float(np.max(np.abs(rounded[k]))), "sum_abs_q": float(np.sum(np.abs(rounded[k]))),
                  "conditioning": conditioning(rows, classes), "conditioning_all_atoms_free": conditioning(rows, list(range(len(classes)))),
                  "q_without_restraint": resp(data, top, s, restrained=False)["charges"], "halves_differ_e": largest(*halves),
                  "fit_rms_au": [float(np.sqrt(np.mean((r @ np.array(rounded[k]) - v) ** 2))) for r, v in zip(rows, data.esp, strict=True)]}  # fmt: skip
        out[k]["restraint_moves_e"] = largest(out[k]["q_without_restraint"], fits[k]["charges"])
        if len(data.conformers) > 1:
            single = {c: resp(data.only([c]), top, s)["charges"] for c in data.conformers}
            out[k]["single_conformer_fits"] = single
            out[k]["conformer_fits_differ_e"] = largest(*(single[c] for c in data.conformers[:2]))
    # the engine's Drude particles are charges at a finite distance, the fit uses point dipoles
    lin = [design(top, x, p) @ np.array(q) for x, p in zip(data.x, data.pts, strict=True)]
    eng = [engine_potential(top, np.array(q), x, p) for x, p in zip(data.x, data.pts, strict=True)]
    once = resp(data, top, target=[v - (e - m) for v, e, m in zip(data.esp, eng, lin, strict=True)])["charges"]
    out["finite_displacement"] = {"esp_rms_difference_au": [float(np.sqrt(np.mean((e - m) ** 2))) for e, m in zip(eng, lin, strict=True)],
                                  "correcting_the_fit_moves_e": largest(once, fits["r1c"]["charges"])}  # fmt: skip
    out["well_determined"] = (
        "ill-determined" if out["r1c"]["halves_differ_e"] > out["refit_moves_e"] else "no sign of it"
    )
    if species == "PF6":
        out["well_determined"] = "not applicable: the refit moves nothing"
    return out


def limits(species: str, top) -> dict:
    """Diagnostic, added after the results of README §6.1 to §6.3, no reading: what keeps the refit from the error of a fit without
    Drude particles? Each case with its RMS ESP error on the fit points and its RMS dipole error over the snapshots (point dipoles):
    the refit; its stage 1 (CH₂/CH₃ atoms not yet equal); the smallest ESP error that any charges reach (one stage, no restraint,
    equivalent atoms equal); the refit with only a part of the molecule's charges acting on its own Drude particles; none of them."""
    data = load_data(species)
    n, xa = len(data.elements), [x * 10.0 for x in data.x]
    snaps = json.loads((RESULTS / f"r1_snapshots_{species}.json").read_text())["snapshots"].values()

    def errors(q, keep) -> dict:
        esp = [design(top, x, p, keep=keep) @ q - v for x, p, v in zip(data.x, data.pts, data.esp, strict=True)]
        mu = []
        for s in snaps:
            x = np.array(s["desc"]["xyz_com_angstrom"]) / 10.0
            own = (dipole_map(top, x, keep) @ q).reshape(-1, 3).sum(axis=0) + (q[:, None] * x).sum(axis=0) * BOHR_PER_NM
            mu.append(own - np.array(s["desc"]["dipole_au"]))
        return {"esp_rms_au": [float(np.sqrt(np.mean(e**2))) for e in esp], "largest_q": float(np.max(np.abs(q))),
                "snapshot_dipole_rms_error_D": float(np.sqrt(np.mean(np.sum(np.square(mu), axis=1)))) * prc.DEBYE_PER_EBOHR}  # fmt: skip

    def rows(keep) -> list:
        return [design(top, x, p, keep=keep) for x, p in zip(data.x, data.pts, strict=True)]

    cases = {"refit": None, "refit, 1-4 pairs only": lambda w: w == top.scale_14_coulomb, "refit, 1-5 and beyond only": lambda w: w == 1.0,
             "R1's q' alone": lambda w: w < 0}  # fmt: skip
    out = {}
    for tag, keep in cases.items():
        f = prc.resp_two_stage(
            data.elements, data.bonds, xa, data.pts, data.esp, data.charge, data.restrained, design=rows(keep)
        )
        out[tag] = errors(np.array(f["charges"]), keep)
        out[tag]["stage1_esp_rms_au"] = errors(np.array(f["stage1"]), keep)["esp_rms_au"]
        best = prc.resp_stage(
            xa, data.pts, data.esp, data.charge, f["classes"], [True] * n, None, [0.0] * n, design=rows(keep)
        )
        out[tag]["one_stage_unrestrained"] = errors(best, keep)
        if tag == "refit":
            mu = (dipole_map(top, data.x[0]) @ np.array(f["charges"])).reshape(-1, 3) * prc.DEBYE_PER_EBOHR
            out[tag]["self_dipoles_D"] = dict(
                zip([str(a) for a in top.drude.atom], np.linalg.norm(mu, axis=1).tolist(), strict=True)
            )
    return out


def candidate_params(doc: dict, fits: dict) -> dict:
    """R1's parameter file with the candidate charges, marked as such; α, K_LJ and everything else are R1's."""
    new = json.loads(json.dumps(doc))
    new["stage"] = "R1 CANDIDATE, not approved"
    new["choices"]["charges"] = (
        "studies/2026-12-31_r1-qprime-selfdipoles: RESP with the self-induced dipoles in the potential"
    )
    for sp, f in fits.items():
        for atom, q in zip(new["species"][sp]["atoms"], f["q_candidate"], strict=True):
            atom["q_e"] = q
    return new


# --- the readings (README §3) --------------------------------------------------------------------------------------


def fit_reading(candidate: dict, r1: dict) -> dict:
    """The rule of #197 §4, by sign only: a defect if both the ESP error (at every minimum the charges were fitted to) and the RMS
    dipole error over the snapshots are larger than those of R1's q′ alone."""
    c = candidate["fitted_to"]
    esp = all(
        candidate["minima"][k]["esp_with_self_dipoles"]["rms_au"] > r1["minima"][k]["esp_permanent"]["rms_au"]
        for k in c
    )
    any_esp = any(
        candidate["minima"][k]["esp_with_self_dipoles"]["rms_au"] > r1["minima"][k]["esp_permanent"]["rms_au"]
        for k in c
    )
    mu = candidate["snapshot_dipole_rms_error_with_self_dipoles_D"] > r1["snapshot_dipole_rms_error_permanent_D"]
    reading = "fails (defect)" if esp and mu else "succeeds in part" if any_esp or mu else "succeeds in full"
    return {"esp_error_larger": any_esp, "dipole_error_larger": mu, "reading": reading}


def evidence(fit: dict, determined: dict, pairs: dict) -> str:
    """The table at the end of README §3."""
    if any(r["reading"].startswith("fails") for r in fit.values()) or "ill-determined" in determined.values():
        return "against the candidate"
    if any("overbinds" in r for r in pairs.values()):
        return "mixed"
    return "for the candidate"


def report(local: Path) -> dict:
    raw = {
        k: json.loads((local / f"{k}.json").read_text()) for k in ("fit", "monomers", "conformers", "pairs", "limits")
    }
    pairs = {
        sp: {m: nc.judge_pairs(m, rows, nc.qm_pairs(sp)) for m, rows in by.items()}
        for sp, by in raw["pairs"]["rows"].items()
    }
    before = json.loads((BEFORE / "result.json").read_text())
    repeat = max(abs(a[k] - b[k]) for sp in PAIRS for a, b in zip(raw["pairs"]["rows"][sp]["r1"], before["pair_rows"][sp]["r1"], strict=True)
                 for k in ("coulomb", "lj", "induction", "self_dipole", "response", "total"))  # fmt: skip
    fit = {sp: fit_reading(raw["monomers"][sp]["r1c"], raw["monomers"][sp]["r1"]) for sp in SOLVENTS}
    determined = {sp: f["well_determined"] for sp, f in raw["fit"].items()}
    readings = {sp: pairs[sp]["r1c"]["total"]["reading"] for sp in PAIRS}
    return {
        "study": STUDY.name, "status": "CANDIDATE: not approved, nothing adopted", "fit": raw["fit"],
        "readings": {"fit": fit, "determined": determined, "pairs": readings,
                     "conformers": {sp: raw["conformers"][sp]["r1c"]["reading"] for sp in raw["conformers"]},
                     "evidence": evidence(fit, determined, readings)},
        "diagnostic_limits": raw["limits"], "monomers": raw["monomers"], "conformers": raw["conformers"], "pairs": pairs, "pair_rows": raw["pairs"]["rows"],
        "pair_files_sha256": raw["pairs"]["files_sha256"], "model_sha256": raw["pairs"]["model_sha256"],
        "largest_difference_to_197_r1_pairs_kjmol": repeat, "openmm": nc.oracle.mm.version.version,
    }  # fmt: skip


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    for cmd in ("fit", "limits", "monomers", "conformers", "pairs", "report"):
        p = sub.add_parser(cmd)
        p.add_argument("--out", type=Path, required=True)
        if cmd == "fit":
            p.add_argument("--params", type=Path, required=True)
            p.add_argument("--candidate", type=Path, required=True)
        if cmd == "pairs":
            p.add_argument("--runs", type=Path, required=True)
        if cmd == "report":
            p.add_argument("--local", type=Path, default=LOCAL)
    a = ap.parse_args()
    if a.cmd in ("fit", "limits"):
        tops = {
            sp: nc.fs.single_molecule(nc.fs.read_document(nc.PACKAGES / f"{sp.lower()}_r1.ucsys"), sp) for sp in FITTED
        }
    if a.cmd == "fit":
        doc = json.loads(a.params.read_text())
        res = {sp: fit_species(sp, [at["q_e"] for at in doc["species"][sp]["atoms"]], top) for sp, top in tops.items()}
        nc.dump(a.candidate, candidate_params(doc, res))
    elif a.cmd == "limits":
        res = {sp: limits(sp, tops[sp]) for sp in SOLVENTS}
    elif a.cmd == "monomers":
        res = {sp: {m: nc.monomers(m, sp) for m in MODELS} for sp in SOLVENTS}
    elif a.cmd == "conformers":
        res = {sp: {m: nc.conformers(m, sp) for m in MODELS} for sp in ("EMC", "DMC")}
    elif a.cmd == "pairs":
        res = {"rows": {}, "files_sha256": {}, "model_sha256": {}}
        for sp in PAIRS:
            f = a.runs / nc.PAIR_FILES[sp]
            res["files_sha256"][sp] = hashlib.sha256(f.read_bytes()).hexdigest()
            models = {m: nc.load_model(m, sp, nc.PACKAGES) for m in MODELS}
            res["rows"][sp] = {m: nc.pair_rows(md, json.loads(f.read_text())) for m, md in models.items()}
            res["model_sha256"][sp] = {m: nc.model_sha256(md.doc, sp) for m, md in models.items()}
    else:
        res = report(a.local)
    nc.dump(a.out, res)
    print(f"wrote {a.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
