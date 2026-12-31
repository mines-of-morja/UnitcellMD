"""Cohesion step 2 packages: M1's neat liquids with the charge variants B1 and B2, plus three gas copies each.

    ucmd-builder/.venv/bin/python studies/2026-12-31_cohesion-step2/make_packages.py [--data DIR] [--studies DIR]

Plan: README.md (proposal B, step 2). Every package here is a diagnostic, never a model.

- m1 / m0: the source package unchanged (the controls; EMC's control is SC-7's e100 run, so no EMC m1 is written).
- b1: every charge divided by 1.14, the factor of LigParGen's "1.14*CM1A-LBCC" (Dodda et al. 2017), as step 0's
  recipes. The script refuses a source whose provenance does not name that charge model.
- b2: R1's permanent charges q' (tools/qm/pol_r1_params.py, built by ucmd-build with fixed_charge = true into
  local/packages/<species>_b2_one.ucsys, prepare.sh step 2). Only the charges are copied: the script first checks that
  the atoms (name, element, mass, type), the bonded terms, the LJ parameters of the molecule's types and the 1-4
  scaling are equal to M1's, and that the q' sum to the formal charge within 1e-9 e.
- Liquid: the minimized source box, positions unchanged. Gas: its first molecule, centred, not periodic, three copies
  only so that each gas run gets its own seed (SC-7's method).

Source packages are run data, not in git: they are read under --data (default: the environment's UCMD_DATA, else the
repository root). Packages are written to <studies>/<study>/packages (default: this repository's studies/).
"""

from __future__ import annotations

import argparse
import datetime
import hashlib
import json
import os
import shutil
from dataclasses import dataclass
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
os.environ.setdefault("UCMD_SPEC_DIR", str(ROOT / "spec"))

CHARGE_FACTOR = 1.14  # LigParGen's 1.14*CM1A-LBCC (Dodda et al. 2017; the packages' provenance)
CHARGE_MODEL = "1.14*CM1A-LBCC"
NEUTRAL_TOL_E = 1e-9
NOTE = "cohesion step 2 (proposal B): a diagnostic, never a model"


@dataclass(frozen=True)
class Species:
    molecule: str
    source: str  # relative to the data root
    models: tuple[str, ...]
    liquid_study: str
    gas_study: str


SPECIES = {
    # SC-1's minimized 500-EMC box, the source of SC-7's e100 (M1 at the ADR 0020 statics), which is EMC's control
    "emc": Species("EMC", "studies/2026-11-25_timestep-emc-1fs/systems/emc_500_s1/minimized.ucsys",
                   ("b1", "b2"), "2026-12-31_cohesion-step2", "2026-12-31_cohesion-step2-gas"),
    # the DMC box whose run gave step 0's frames (2026-11-17_solvent-densities-tail-on, dmc_pure)
    "dmc": Species("DMC", "studies/2026-11-17_solvent-densities-tail-on/systems/dmc_pure/minimized.ucsys",
                   ("m1", "b1", "b2"), "2026-12-31_cohesion-step2", "2026-12-31_cohesion-step2-gas"),
    # M0's EC (LigParGen), whose run gave step 0's EC frames (2026-11-20_ec-opls-test, ec_ligpargen_1000), 39 C
    "ec": Species("EC", "studies/2026-11-20_ec-opls-test/systems/ec_ligpargen_1000/minimized.ucsys",
                  ("m0", "b1"), "2026-12-31_cohesion-step2-ec", "2026-12-31_cohesion-step2-ec-gas"),
}  # fmt: skip


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_charge_model(doc: dict) -> None:
    """Refuse a package whose provenance does not name LigParGen's 1.14*CM1A-LBCC charges (B1 undoes that factor)."""
    if CHARGE_MODEL not in json.dumps(doc.get("provenance")):
        raise SystemExit(f"{doc.get('name')}: provenance does not name {CHARGE_MODEL}; B1 is undefined")


def b1_charges(atoms: list[dict]) -> list[float]:
    return [a["charge_e"] / CHARGE_FACTOR for a in atoms]


def b2_charges(m1: dict, b2: dict, molecule: str) -> list[float]:
    """R1's q' from the one-molecule B2 package, after checking that nothing but the charges differs from M1."""
    t1, t2 = m1["molecule_types"][molecule], b2["molecule_types"][molecule]
    for key in sorted(set(t1) | set(t2)):
        if key not in ("atoms", "description") and t1.get(key) != t2.get(key):
            raise SystemExit(f"B2 {molecule}: '{key}' differs from M1")
    if len(t1["atoms"]) != len(t2["atoms"]):
        raise SystemExit(f"B2 {molecule}: atom count differs from M1")
    for i, (a1, a2) in enumerate(zip(t1["atoms"], t2["atoms"], strict=True)):
        k1 = {k: v for k, v in a1.items() if k != "charge_e"}
        k2 = {k: v for k, v in a2.items() if k != "charge_e"}
        if k1 != k2:
            raise SystemExit(f"B2 {molecule}: atom {i} differs from M1 beyond its charge: {k1} vs {k2}")
    f1, f2 = m1["forcefield"], b2["forcefield"]
    for key in ("combination_rule", "scale_14_lj", "scale_14_coulomb"):
        if f1[key] != f2[key]:
            raise SystemExit(f"B2 {molecule}: forcefield '{key}' differs from M1")
    for t in sorted({a["type"] for a in t1["atoms"]}):
        if f1["atom_types"][t] != f2["atom_types"].get(t):
            raise SystemExit(f"B2 {molecule}: LJ of type {t} differs from M1")
    q = [a["charge_e"] for a in t2["atoms"]]
    if abs(sum(q) - t1["formal_charge_e"]) > NEUTRAL_TOL_E:
        raise SystemExit(f"B2 {molecule}: q' sum to {sum(q)!r}, not {t1['formal_charge_e']}")
    return q


def variant(base: dict, sp: Species, model: str, b2_pkg: Path | None) -> tuple[dict, dict]:
    """The force field of one model: (system.json with its charges set, the transform record)."""
    doc = json.loads(json.dumps(base))
    atoms = doc["molecule_types"][sp.molecule]["atoms"]
    if model in ("m1", "m0"):
        return doc, {"kind": "none", "note": f"{NOTE}; the control, the source force field unchanged"}
    if model == "b1":
        check_charge_model(base)
        q = b1_charges(atoms)
        transform = {"kind": "charge_scale", "factor": 1.0 / CHARGE_FACTOR,
                     "note": f"{NOTE}; B1: every charge / 1.14 ({CHARGE_MODEL}, Dodda et al. 2017)"}  # fmt: skip
    elif model == "b2":
        if b2_pkg is None:
            raise SystemExit("b2 needs its one-molecule package")
        q = b2_charges(base, json.loads((b2_pkg / "system.json").read_text()), sp.molecule)
        transform = {"kind": "charge_replace", "charges_e": q,
                     "from": {"package": b2_pkg.name, "system_json_sha256": sha256(b2_pkg / "system.json")},
                     "note": f"{NOTE}; B2: R1's q' (tools/qm/pol_r1_params.py), M1's LJ and bonded terms"}  # fmt: skip
    else:
        raise SystemExit(f"unknown model {model}")
    for a, qi in zip(atoms, q, strict=True):
        a["charge_e"] = qi
    return doc, transform


def provenance(base: dict, src: Path, src_label: str, transform: dict, notes: str) -> dict:
    return {
        "created_by": "studies/2026-12-31_cohesion-step2/make_packages.py",
        "created_utc": datetime.datetime.now(datetime.UTC).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "derived_from": {
            "package": src_label,
            "system_json_sha256": sha256(src / "system.json"),
            "provenance": base.get("provenance"),
        },
        "transform": transform,
        "notes": notes,
    }


def gas_copy(doc: dict, molecule: str, name: str) -> dict:
    g = json.loads(json.dumps(doc))
    g.update(
        name=name,
        periodicity=[False, False, False],
        cell_nm=None,
        components=[{"molecule_type": molecule, "count": 1}],
        atom_count=len(doc["molecule_types"][molecule]["atoms"]),
    )
    return g


def write(out: Path, doc: dict, positions: np.ndarray) -> None:
    from ucmd_spec.system import validate_system_package

    if out.exists():
        shutil.rmtree(out)
    out.mkdir(parents=True)
    (out / "system.json").write_text(json.dumps(doc, indent=1, sort_keys=True, allow_nan=False) + "\n")
    np.save(out / "positions.npy", positions)
    report = validate_system_package(out)
    if not report.ok:
        raise SystemExit(f"{out.name}: {report.error}")


def make_species(key: str, data: Path, studies: Path, local: Path) -> None:
    sp = SPECIES[key]
    src = data / sp.source
    base = json.loads((src / "system.json").read_text())
    if [c["molecule_type"] for c in base["components"]] != [sp.molecule]:
        raise SystemExit(f"{src}: expected a one-component {sp.molecule} liquid")
    x = np.load(src / "positions.npy")
    n = len(base["molecule_types"][sp.molecule]["atoms"])
    for model in sp.models:
        b2_pkg = local / "packages" / f"{key}_b2_one.ucsys" if model == "b2" else None
        doc, transform = variant(base, sp, model, b2_pkg)
        liq = json.loads(json.dumps(doc))
        liq["name"] = f"{key}_{model}"
        liq["provenance"] = provenance(base, src, sp.source, transform, "minimized source liquid; charges per model")
        write(studies / sp.liquid_study / "packages" / f"{key}_{model}.ucsys", liq, x)
        for s in (1, 2, 3):
            name = f"gas_{key}_{model}_s{s}"
            g = gas_copy(doc, sp.molecule, name)
            g["provenance"] = provenance(base, src, sp.source, transform, "first molecule of the liquid, centred")
            write(studies / sp.gas_study / "packages" / f"{name}.ucsys", g, x[:n] - x[:n].mean(axis=0))
        q = doc["molecule_types"][sp.molecule]["atoms"]
        print(f"{key}_{model}: ok ({transform['kind']}), sum q {sum(a['charge_e'] for a in q):+.1e} e; gas s1..s3")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--data", type=Path, default=Path(os.environ.get("UCMD_DATA", ROOT)))
    ap.add_argument("--studies", type=Path, default=HERE.parent)
    ap.add_argument("--species", nargs="+", default=list(SPECIES), choices=list(SPECIES))
    a = ap.parse_args()
    for key in a.species:
        make_species(key, a.data.resolve(), a.studies.resolve(), HERE / "local")


if __name__ == "__main__":
    main()
