"""One diagnostic variant of a neat-DMC package: exactly one kind of term changed. NEVER A MODEL.

    ucmd-analysis/.venv/bin/python make_package.py IN.ucsys OUT.ucsys --lj-depth F | --charges F | --torsions F | --density F

--lj-depth   epsilon of every atom type x F
--charges    every charge x F
--torsions   the Ryckaert-Bellemans terms without a hydrogen x F (barrier and cis-trans gap both x F)
--density    molecule centres moved apart so that the density is F times that of IN; molecules keep their shape
"""

import argparse
import json
import shutil
from datetime import UTC, datetime
from pathlib import Path

import numpy as np


def backbone(mol: dict, dihedral: dict) -> bool:
    return all(mol["atoms"][i]["element"] != "H" for i in dihedral["atoms"])


def change(doc: dict, kind: str, f: float) -> dict:
    """The system with one kind of term scaled; in place, and returned."""
    (mol,) = doc["molecule_types"].values()
    if kind == "lj_depth":
        for t in doc["forcefield"]["atom_types"].values():
            t["epsilon_kjmol"] *= f
    elif kind == "charges":
        for a in mol["atoms"]:
            a["charge_e"] *= f
    elif kind == "torsions":
        for d in mol["dihedrals"]:
            if backbone(mol, d):
                assert d["form"] == "ryckaert-bellemans"
                d["params"] = {k: v * f for k, v in d["params"].items()}
    else:
        raise ValueError(kind)
    return doc


def expand(x: np.ndarray, box: np.ndarray, n_mol: int, f: float) -> tuple[np.ndarray, np.ndarray]:
    """Positions and box at density x f: molecules are made whole and moved as rigid bodies."""
    s = f ** (-1.0 / 3.0)
    m = x.reshape(n_mol, -1, 3)
    m = m - box * np.round((m - m[:, :1]) / box)
    centre = m.mean(axis=1, keepdims=True)
    return (m - centre + s * centre).reshape(-1, 3), s * box


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("source", type=Path)
    ap.add_argument("out", type=Path)
    one = ap.add_mutually_exclusive_group(required=True)
    for name in ("--lj-depth", "--charges", "--torsions", "--density"):
        one.add_argument(name, type=float)
    a = ap.parse_args()
    ((kind, f),) = (
        (k, v) for k, v in vars(a).items() if k in ("lj_depth", "charges", "torsions", "density") and v is not None
    )
    doc = json.loads((a.source / "system.json").read_text())
    x = np.load(a.source / "positions.npy").astype(np.float64)
    (comp,) = doc["components"]
    if kind == "density":
        cell = np.array(doc["cell_nm"], dtype=float)
        assert np.allclose(cell, np.diag(np.diag(cell)))
        x, box = expand(x, np.diag(cell), comp["count"], f)
        doc["cell_nm"] = np.diag(box).tolist()
    else:
        change(doc, kind, f)
    doc["name"] = a.out.stem
    doc["description"] = f"DIAGNOSTIC, never a model: M1's neat DMC with {kind} x {f}"
    doc["provenance"] = {
        "created_by": "studies/2026-12-31_m1-dmc-sensitivity/make_package.py",
        "created_utc": datetime.now(UTC).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "notes": doc["description"],
        "derived_from": {"package": a.source.name, "provenance": doc.get("provenance")},
    }
    part = a.out.with_suffix(".part")
    shutil.rmtree(part, ignore_errors=True)
    part.mkdir(parents=True)
    np.save(part / "positions.npy", x)
    (part / "system.json").write_text(json.dumps(doc, indent=1))
    part.rename(a.out)
    print(a.out)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
