"""SC-7 step 1a packages: EMC with every EMC LJ epsilon scaled by s_eps in {1.00, 0.85, 0.70}, s_sigma = 1.00.

    ucmd-builder/.venv/bin/python studies/2026-12-07_sc7-step1a/make_packages.py

Design: docs/design/SC-7-emc-refit.md §6 item 1 (step 1a) and §7 (Q2 option A, Q6 the wider map; approved by the author
2026-11-28). The factors are map points (probe values), not model parameters.

- Liquid: SC-1's minimized 500-EMC box (studies/2026-11-25_timestep-emc-1fs, emc_500_s1), the force field changed
  only in the epsilon of the EMC.* atom types. 1-4 LJ pairs use the same types (scale_14_lj), so they scale too; charges
  and bonded terms are unchanged. Written to this study's packages/.
- Gas: the first molecule of the same scaled package, centred, not periodic (the method of
  studies/2026-11-27_emc-dhvap-baseline), three copies per factor only so that each gas run gets its own seed.
  Written to ../2026-12-07_sc7-step1a-gas/packages/.
- The corner s_eps = 1.00 is rerun, not taken from SC-1: the fit uses the ADR 0020 statics scheme (design, protocol note).
"""

from __future__ import annotations

import datetime
import hashlib
import json
import os
import shutil
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
GAS = HERE.parent / "2026-12-07_sc7-step1a-gas"
os.environ.setdefault("UCMD_SPEC_DIR", str(ROOT / "spec"))
from ucmd_spec.system import validate_system_package

SRC = ROOT / "studies/2026-11-25_timestep-emc-1fs/systems/emc_500_s1/minimized.ucsys"
FACTORS = {"e100": 1.00, "e085": 0.85, "e070": 0.70}  # design §6 item 1: s_eps in {0.85, 0.70}, plus the corner
S_SIGMA = 1.00
NOTE = "SC-7 step 1a map point (design §6 item 1, approved 2026-11-28): a probe value, not a model parameter"


def scale_emc_lj(doc: dict, s_eps: float, s_sigma: float) -> dict:
    """Scale epsilon and sigma of every EMC.* atom type in place; return the transform record."""
    types = sorted(t for t in doc["forcefield"]["atom_types"] if t.startswith("EMC."))
    if not types:
        raise SystemExit("no EMC.* atom types")
    for t in types:
        doc["forcefield"]["atom_types"][t]["epsilon_kjmol"] *= s_eps
        doc["forcefield"]["atom_types"][t]["sigma_nm"] *= s_sigma
    return {"kind": "lj_scale", "types": types, "epsilon_factor": s_eps, "sigma_factor": s_sigma, "note": NOTE}


def provenance(doc: dict, src: Path, transform: dict, notes: str) -> dict:
    return {
        "created_by": "studies/2026-12-07_sc7-step1a/make_packages.py",
        "created_utc": datetime.datetime.now(datetime.UTC).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "derived_from": {
            "package": str(src.relative_to(ROOT)),
            "system_json_sha256": hashlib.sha256((src / "system.json").read_bytes()).hexdigest(),
            "provenance": doc.get("provenance"),
        },
        "transform": transform,
        "notes": notes,
    }


def write(out: Path, doc: dict, positions: np.ndarray) -> None:
    if out.exists():
        shutil.rmtree(out)
    out.mkdir(parents=True)
    (out / "system.json").write_text(json.dumps(doc, indent=1, sort_keys=True, allow_nan=False) + "\n")
    np.save(out / "positions.npy", positions)
    report = validate_system_package(out)
    if not report.ok:
        raise SystemExit(f"{out.name}: {report.error}")


def main() -> None:
    base = json.loads((SRC / "system.json").read_text())
    if [c["molecule_type"] for c in base["components"]] != ["EMC"]:
        raise SystemExit("expected a one-component EMC liquid")
    x = np.load(SRC / "positions.npy")
    n_mol = len(base["molecule_types"]["EMC"]["atoms"])
    for tag, f in FACTORS.items():
        doc = json.loads(json.dumps(base))
        transform = scale_emc_lj(doc, f, S_SIGMA)
        liq = json.loads(json.dumps(doc))
        liq["name"] = f"emc_{tag}"
        liq["provenance"] = provenance(base, SRC, transform, "SC-1 1 fs minimized liquid, EMC LJ scaled")
        write(HERE / "packages" / f"emc_{tag}.ucsys", liq, x)
        print(f"emc_{tag}: ok, liquid, s_eps {f}, s_sigma {S_SIGMA}")
        for s in (1, 2, 3):
            g = json.loads(json.dumps(doc))
            g.update(name=f"gas_{tag}_s{s}", periodicity=[False, False, False], cell_nm=None,
                     components=[{"molecule_type": "EMC", "count": 1}], atom_count=n_mol)  # fmt: skip
            g["provenance"] = provenance(base, SRC, transform, "first molecule of the liquid, centred; gas phase")
            xg = x[:n_mol] - x[:n_mol].mean(axis=0)
            write(GAS / "packages" / f"gas_{tag}_s{s}.ucsys", g, xg)
        print(f"gas_{tag}_s1..s3: ok, 1 EMC, {n_mol} atoms, not periodic")


if __name__ == "__main__":
    main()
