"""How much 1e-6 e on DMC's carbonyl O changes the energies of cohesion step 0 (PR #186), without a rerun of it.

    tools/oracle/.venv/bin/python docs/research/r1-misses/rounding_energy.py LOCAL

LOCAL is the `local/` folder of studies/2026-12-23_cohesion-step0 (packages dmc_b2 and dmc_r1, frames of DMC). On frame
0 the charge of O02 is moved by +-1e-3 e; the central difference gives d(energy per molecule)/dq. About 2.5 min.
"""

import copy
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[3]
sys.path[:0] = [str(ROOT / "tools/ffcheck"), str(ROOT / "tools/oracle")]
import fixed_structure as fs

H, UNIT = 1e-3, 1e-6  # e: the step of the difference, the rounding correction


def main(local: Path) -> None:
    frames = dict(np.load(local / "frames/dmc_pure_T25C.npz"))
    for model in ("b2", "r1"):
        doc = fs.read_document(local / f"packages/dmc_{model}.ucsys")
        n = len(doc["molecule_types"]["DMC"]["atoms"])
        doc["atom_count"] = frames["positions_nm"].shape[1]
        doc["components"][0]["count"] = doc["atom_count"] // n
        doc["cell_nm"], doc["periodicity"] = frames["boxes_nm"][0].tolist(), [True] * 3
        e = []
        for h in (H, -H):
            d = copy.deepcopy(doc)
            next(a for a in d["molecule_types"]["DMC"]["atoms"] if a["name"] == "O02")[
                "charge_e"
            ] += h
            e.append(
                fs.liquid_terms(d, frames, select=[0], scf_platform="CPU")["per_molecule_kJ_mol"]
            )
        for k in ("coulomb", "induction", "total"):
            print(
                f"{model} {k}: {(e[0][k] - e[1][k]) / (2 * H) * UNIT:+.2e} kJ/mol per molecule for +1e-6 e"
            )


if __name__ == "__main__":
    main(Path(sys.argv[1]))
