"""Neat EMC between M1 and R0 (README §2): the packages, made from R0's box and M1's force field.

    python variants.py R0_PACKAGE M1_PACKAGE OUT_DIR
"""

import copy
import json
import shutil
import sys
from pathlib import Path

LJ_SCALE = 0.9764  # OPLS&Pol's factor on epsilon for EMC–EMC pairs
NAMES = ("m1", "m1_lj", "q_r0", "no_torsion", "drude_qm1")


def build(r0: dict, m1: dict) -> dict[str, dict]:
    """The packages by name; stops unless M1 and R0 differ only in charges, Drude particles and the epsilon scale."""
    a, b = (p["molecule_types"]["EMC"] for p in (r0, m1))
    types_a, types_b = r0["forcefield"]["atom_types"], m1["forcefield"]["atom_types"]
    for x, y in zip(a["atoms"], b["atoms"], strict=True):
        assert x["element"] == y["element"]
        assert types_a[x["type"]] == types_b[y["type"]], (x["type"], y["type"])
    for key in ("bonds", "angles", "dihedrals", "impropers"):
        assert sorted(json.dumps(t, sort_keys=True) for t in a[key]) == sorted(json.dumps(t, sort_keys=True) for t in b[key]), key
    for key in ("scale_14_lj", "scale_14_coulomb", "combination_rule"):
        assert r0["forcefield"][key] == m1["forcefield"][key], key
    assert r0["forcefield"]["lj_species_scale"] == [{"molecule_types": ["EMC", "EMC"], "epsilon_scale": LJ_SCALE}]

    base = copy.deepcopy(m1)
    for key in ("cell_nm", "components", "atom_count"):
        base[key] = r0[key]
    out = {}
    for name in NAMES[:-1]:
        p = copy.deepcopy(base)
        p["name"], p["description"] = f"emc_200_{name}", f"diagnostic variant '{name}' of M1's EMC, never a model"
        p["provenance"] = {"created_by": "studies/2026-12-31_emc-mobility-ladder/variants.py"}
        mol = p["molecule_types"]["EMC"]
        if name in ("m1_lj", "q_r0"):
            for t in p["forcefield"]["atom_types"].values():
                t["epsilon_kjmol"] *= LJ_SCALE
        for i, atom in enumerate(mol["atoms"]):
            if name == "q_r0":
                atom["charge_e"] = a["atoms"][i]["charge_e"]  # R0's is the sum of core and Drude particle
        if name == "no_torsion":
            for d in mol["dihedrals"]:
                d["params"] = {k: 0.0 if k.endswith("kjmol") else v for k, v in d["params"].items()}
        total = sum(atom["charge_e"] for atom in mol["atoms"])
        assert abs(total) < 1e-5, (name, total)
        mol["atoms"][0]["charge_e"] -= total  # rounding of the printed charges
        out[name] = p
    # the step from the other end: R0 with M1's charges, Drude particles and epsilon scale kept
    p = copy.deepcopy(r0)
    p["name"], p["description"] = "emc_200_drude_qm1", "diagnostic variant 'drude_qm1' of R0's EMC, never a model"
    for atom, y in zip(p["molecule_types"]["EMC"]["atoms"], b["atoms"], strict=True):
        atom["charge_e"] = y["charge_e"]
    out["drude_qm1"] = p
    return out


if __name__ == "__main__":
    r0, m1, dest = (Path(x) for x in sys.argv[1:])
    packages = build(*(json.loads((p / "system.json").read_text()) for p in (r0, m1)))
    for name, package in packages.items():
        folder = dest / f"{name}.ucsys"
        folder.mkdir(parents=True, exist_ok=True)
        (folder / "system.json").write_text(json.dumps(package, indent=1) + "\n")
        shutil.copyfile(r0 / "positions.npy", folder / "positions.npy")
    print("packages:", *packages)
