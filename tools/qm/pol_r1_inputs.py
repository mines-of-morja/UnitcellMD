"""Write the POL-R1 species inputs (tools/qm/r1_inputs/<species>.json) from the builder's templates.

    python3 tools/qm/pol_r1_inputs.py --templates ucmd-builder/src/ucmd_builder/forcefields/opls-aa-carbonates

Each file holds the template's atom order, elements, names and bonds (so that every QM result maps
onto the force-field atoms one to one), the template geometry (Å) and the conformer starts of
design §2.4. The starts are geometry-optimization starts, not parameters: the dihedrals below only
pick the basin.

- DMC: O=C–O–CH3 cis-cis (0°, 0°) and cis-trans (0°, 180°).
- EMC: cis-cis, methyl-trans (cis on the ethyl side, trans on the methyl side) and ethyl-trans,
  each with the C–O–C–C of the ethyl group trans (180°) or gauche (75°): six starts. The design
  names four (cis-cis and cis-trans × trans/gauche); it does not say on which side the cis-trans
  conformer is trans, so both are started and the optimization and deduplication decide.
- EC, VC, PF6: the template geometry. Li: one atom.

It also writes the starts of the new Li⁺ complex minima (design §3.3, job R1-Li1) to
`r1_inputs/li_starts/`: Li⁺ on the carbonyl O of VC along C=O, and Li⁺ on a face, an edge and a
vertex of PF₆⁻, each with Li–F (Li–O) = START_LI_X_A. Optimization starts only.

Runs on the host (Python ≥ 3.11, NumPy). The Psi4 jobs read only these files, so they do not need
the builder checkout inside the container.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import subprocess
import sys
import tomllib
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import pol_r1_common as c

OUT = Path(__file__).resolve().parent / "r1_inputs"
GAUCHE_START_DEG = 75.0
START_LI_X_A = 1.85  # start distance Li–O / Li–F (Å), not a parameter: MP2 optimizes it


def read_template(path: Path) -> dict:
    doc = tomllib.loads(path.read_text())
    scale = 1.0 if doc.get("units", {}).get("length") == "angstrom" else 10.0
    return {
        "elements": [a["element"] for a in doc["atoms"]],
        "names": [a["name"] for a in doc["atoms"]],
        "xyz": (np.array([a["xyz"] for a in doc["atoms"]], float) * scale),
        "bonds": [list(b["atoms"]) for b in doc.get("bonds", [])],
        "charge": int(doc.get("formal_charge", 0)),
    }


def starts(species: str, t: dict) -> list[dict]:
    xyz, el, bonds = t["xyz"], t["elements"], t["bonds"]
    if species not in ("DMC", "EMC"):
        return [{"conformer": "template", "xyz_angstrom": xyz.round(6).tolist()}]
    dh = c.carbonate_dihedrals(el, bonds)
    out = []
    if species == "DMC":
        (d1, d2) = dh
        for name, a, b in (("cis-cis", 0.0, 0.0), ("cis-trans", 0.0, 180.0)):
            y = c.set_dihedral(c.set_dihedral(xyz, bonds, *d1, a), bonds, *d2, b)
            out.append({"conformer": name, "xyz_angstrom": y.round(6).tolist()})
        return out
    # EMC: dh = [O=C–O–C for each ether O ..., C–O–C–C of the ethyl]
    ethyl = dh[-1]
    o_ethyl = ethyl[1]
    d_et = next(d for d in dh[:-1] if d[2] == o_ethyl)
    d_me = next(d for d in dh[:-1] if d[2] != o_ethyl)
    for name, a_et, a_me in (("cc", 0.0, 0.0), ("ct-methyl-trans", 0.0, 180.0),
                             ("tc-ethyl-trans", 180.0, 0.0)):  # fmt: skip
        for tag, a_cc in (("t", 180.0), ("g", GAUCHE_START_DEG)):
            y = c.set_dihedral(xyz, bonds, *d_et, a_et)
            y = c.set_dihedral(y, bonds, *d_me, a_me)
            y = c.set_dihedral(y, bonds, *ethyl, a_cc)
            out.append({"conformer": f"{name}-{tag}", "xyz_angstrom": y.round(6).tolist()})
    return out


def write_xyz(path: Path, el: list[str], xyz: np.ndarray, comment: str) -> None:
    lines = [str(len(el)), comment] + [f"{e} {x:.6f} {y:.6f} {z:.6f}" for e, (x, y, z) in zip(el, xyz, strict=True)]
    path.write_text("\n".join(lines) + "\n")


def li_starts(templates: Path) -> None:
    out = OUT / "li_starts"
    out.mkdir(exist_ok=True)
    vc = read_template(templates / "VC.toml")
    el, x = vc["elements"], vc["xyz"]
    o = next(i for i, e in enumerate(el) if e == "O" and sum(i in b for b in vc["bonds"]) == 1)
    cc = next(j for b in vc["bonds"] if o in b for j in b if j != o)
    u = (x[o] - x[cc]) / np.linalg.norm(x[o] - x[cc])
    write_xyz(out / "li_VC_start.xyz", ["Li", *el], np.vstack([x[o] + START_LI_X_A * u, x]),
              "Li+ on the carbonyl O of VC along C=O (pol_r1_inputs.py)")
    pf = read_template(templates / "PF6.toml")
    el, x = pf["elements"], pf["xyz"] - pf["xyz"][0]
    pf_r = float(np.linalg.norm(x[1]))
    for name, direction, k in (("FACE", (1, 1, 1), 3), ("EDGE", (1, 1, 0), 2), ("VERTEX", (1, 0, 0), 1)):
        u = np.array(direction, float) / np.linalg.norm(direction)
        centre = pf_r / np.sqrt(k)  # distance P to the centroid of the k F atoms
        lateral = pf_r * np.sqrt(1 - 1 / k)  # distance of each of those F from the axis
        r = centre + np.sqrt(START_LI_X_A**2 - lateral**2)
        write_xyz(out / f"li_PF6{name}_start.xyz", ["Li", *el], np.vstack([r * u, x]),
                  f"Li+ on a{'n' if name == 'EDGE' else ''} {name.lower()} of PF6- (pol_r1_inputs.py)")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--templates", type=Path, required=True)
    ap.add_argument("--species", nargs="+", default=list(c.TARGET_SPECIES))
    a = ap.parse_args()
    repo = a.templates.resolve()
    try:
        git = subprocess.run(["git", "-C", str(repo), "rev-parse", "HEAD"], capture_output=True,
                             text=True, check=True).stdout.strip()  # fmt: skip
    except (OSError, subprocess.CalledProcessError):
        git = None
    OUT.mkdir(exist_ok=True)
    for sp in a.species:
        path = a.templates / f"{sp}.toml"
        t = read_template(path)
        doc = {
            "species": sp,
            "charge": t["charge"],
            "elements": t["elements"],
            "names": t["names"],
            "bonds": t["bonds"],
            "template_xyz_angstrom": t["xyz"].round(6).tolist(),
            "starts": starts(sp, t),
            "source": {
                "template": f"ucmd-builder/src/ucmd_builder/forcefields/{repo.name}/{sp}.toml",
                "template_sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
                "builder_git": git,
                "note": "geometry-optimization starts only (pol_r1_inputs.py)",
            },
        }
        (OUT / f"{sp}.json").write_text(json.dumps(doc, indent=1) + "\n")
        print(sp, len(doc["starts"]), "start(s)")
    li_starts(a.templates)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
