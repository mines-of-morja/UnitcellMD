"""Li+(EC)4 again, from twisted rings (README.md): the start structure, the check after the optimization, the result.

    python li_ec4.py start                      write li_ec4_twisted.xyz from structures stored in git
    python li_ec4.py gate GEOMETRY.json         after the optimization: are the rings twisted, is the energy lower?
    python li_ec4.py evaluate GEOMETRY.json SINGLE_POINT.json [--out result.json]

`start` and `gate` need numpy (ucmd-analysis/.venv). `evaluate` uses T6's own functions and so needs OpenMM
(tools/oracle/.venv). Exit 0: passes; 1: does not. Lengths in angstrom, angles in degrees, energies as named.
"""

from __future__ import annotations

import argparse
import itertools
import json
import re
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
CLUSTERS = REPO / "tools/qm/results/t6_clusters_wb97m-v_sp.json"  # all five clusters, geometries included
DIMERS = REPO / "tools/qm/results/t6_dimers_wb97m-v_sp.json"
START = HERE / "li_ec4_twisted.xyz"

# Atoms of one EC, in the order of every T6 cluster: O(carbonyl) C O C C O H H H H
N_EC = 10
CARBONATE, RING, HYDROGENS = [0, 1, 2, 5], [2, 3, 4, 5], [6, 7, 8, 9]
SENSES = (+1, -1, -1, -1)  # README, "Start": the flat cluster's residual pattern + - - + with one ring inverted
E_FLAT = -1375.66476819  # hartree, wB97X-D/def2-SVP, last step of the flat optimization (Psi4 log, 2026-11-25)
KCAL_PER_HARTREE = 4.3597447222071e-18 * 6.02214076e23 / 4184.0  # CODATA 2018, thermochemical calorie
TWIST_MIN = 7.1  # halfway between the flat cluster (0.64) and the least twisted ring of n = 1-3 (13.60)

Atoms = list[tuple[str, float, float, float]]


def split(atoms: Atoms) -> tuple[list[str], np.ndarray]:
    return [a[0] for a in atoms], np.array([a[1:] for a in atoms], dtype=float)


def rings(x: np.ndarray) -> list[np.ndarray]:
    """The four EC of Li+(EC)4, atom 0 being Li."""
    return [x[1 + N_EC * k : 1 + N_EC * (k + 1)] for k in range(4)]


def twist(ec: np.ndarray) -> float:
    """Torsion O-C-C-O of the ring. Its sign is the sense of the twist and does not depend on the direction."""
    a, b, c, d = ec[RING]
    axis = (c - b) / np.linalg.norm(c - b)
    v = (a - b) - (a - b) @ axis * axis
    w = (d - c) - (d - c) @ axis * axis
    return float(np.degrees(np.arctan2(np.cross(axis, v) @ w, v @ w)))


def fit(moving: np.ndarray, target: np.ndarray, det: int = 1) -> np.ndarray:
    """Rotation R (row vectors, determinant `det`) with moving @ R closest to target, both centred (Kabsch)."""
    u, _, vt = np.linalg.svd(moving.T @ target)
    d = np.sign(np.linalg.det(u @ vt)) * det
    return u @ np.diag([1.0, 1.0, d]) @ vt


def place(free: np.ndarray, flat: np.ndarray, sense: int) -> np.ndarray:
    """The twisted free EC in the place of a flat one: its planar O=C(O)O group on the flat one's (least squares),
    then shifted so that the carbonyl O does not move. The other sense is the mirror image."""
    ec = free.copy()
    if np.sign(twist(ec)) != sense:
        ec[:, 0] *= -1.0
    a, b = ec[CARBONATE], flat[CARBONATE]
    ec = (ec - a.mean(axis=0)) @ fit(a - a.mean(axis=0), b - b.mean(axis=0))
    ec += flat[0] - ec[0]
    for i, j in ((6, 7), (8, 9)):  # a mirror image exchanges the two H of a CH2: keep their labels
        if np.linalg.norm(ec[i] - flat[i]) > np.linalg.norm(ec[j] - flat[i]):
            ec[[i, j]] = ec[[j, i]]
    return ec


def symmetry(x: np.ndarray, tol: float) -> int:
    """Number of symmetry operations (the identity included) of Li+(EC)4 that map every atom within `tol`."""
    x = x - x[0]
    inner = [[0, 1, 2, 3, 4, 5, *h] for h in ([6, 7, 8, 9], [7, 6, 9, 8])]
    inner += [[0, 1, 5, 4, 3, 2, *h] for h in ([8, 9, 6, 7], [9, 8, 7, 6])]
    count = 0
    for p in itertools.permutations(range(4)):
        for choice in itertools.product(inner, repeat=4):
            y = x[[0] + [1 + N_EC * p[k] + j for k in range(4) for j in choice[k]]]
            count += any(np.abs(x @ fit(x, y, det) - y).max() < tol for det in (1, -1))
    return count


def closest_contact(x: np.ndarray) -> float:
    r = rings(x)
    return min(float(np.linalg.norm(a[:, None] - b[None], axis=2).min()) for a, b in itertools.combinations(r, 2))


def describe(x: np.ndarray) -> dict:
    return {
        "twist_deg": [round(twist(r), 2) for r in rings(x)],
        "li_o_angstrom": [round(float(np.linalg.norm(r[0] - x[0])), 4) for r in rings(x)],
        "closest_contact_between_rings_angstrom": round(closest_contact(x), 3),
        "symmetry_operations_within_0.02_angstrom": symmetry(x, 0.02),
    }


def stored() -> tuple[Atoms, np.ndarray]:
    """The flat cluster, and the twisted free EC with the lowest energy, both from T6's stored result."""
    rows = json.loads(CLUSTERS.read_text())
    flat = next(r for r in rows if r["solvents"] == ["EC"] * 4)["complex_xyz"]
    free = [s for r in rows for s in r["solvent_alone"] if s["name"] == "EC"]
    return flat, split(min(free, key=lambda s: s["e_alone_hartree"])["xyz_alone"])[1]


def make_start() -> tuple[list[str], np.ndarray]:
    flat, free = stored()
    el, x = split(flat)
    new = [place(free, ring, sense) for ring, sense in zip(rings(x), SENSES, strict=True)]
    return el, np.vstack([x[:1], *new])


def xyz_text(el: list[str], x: np.ndarray) -> str:
    head = (
        "Li+ EC EC EC EC, T6's flat cluster with the twisted free EC in place of each ring, senses + - - - (li_ec4.py)"
    )
    body = "".join(f"{e:<2} {a:14.8f} {b:14.8f} {c:14.8f}\n" for e, (a, b, c) in zip(el, x, strict=True))
    return f"{len(el)}\n{head}\n{body}"


def optimization_energies(log: Path) -> list[float]:
    """Energies of the cluster (not of the EC alone) in cluster_dft.py's Psi4 output, one per optimizer step."""
    text = log.read_text(errors="replace")
    return [e for e in map(float, re.findall(r"@DF-RKS Final Energy:\s+(-\d+\.\d+)", text)) if e < -1000.0]


def gate(path: Path) -> tuple[bool, dict]:
    (row,) = json.loads(path.read_text())
    x = split(row["complex_xyz"])[1]
    energies = optimization_energies(path.with_name(f"{path.stem}_{Path(row['start']).stem}.out"))
    out = describe(x) | {
        "free_ec_twist_deg": [round(twist(split(s["xyz_alone"])[1]), 2) for s in row["solvent_alone"]],
        "optimizer_energies": len(energies),
        "e_wb97x-d_def2-svp_hartree": energies[-1],
        "below_flat_kcalmol": round((E_FLAT - energies[-1]) * KCAL_PER_HARTREE, 3),
    }
    out["all_rings_twisted"] = all(abs(t) > TWIST_MIN for t in out["twist_deg"])
    out["lower_than_flat"] = energies[-1] < E_FLAT
    return out["all_rings_twisted"] and out["lower_than_flat"], out


def evaluate(geometry: Path, single_point: Path) -> dict:
    sys.path.insert(0, str(REPO / "docs/research/trials/T6"))
    from t6_fit import dft_targets, uncertainties  # the rules of T6's amendments 2 and 5

    ok, geo = gate(geometry)
    (new,) = json.loads(single_point.read_text())
    old = json.loads(CLUSTERS.read_text())
    s_x = uncertainties(json.loads(DIMERS.read_text()))[1]
    result = {"geometry": geo, "gate_passes": ok}
    for name, row in (("flat", next(r for r in old if r["solvents"] == ["EC"] * 4)), ("twisted", new)):
        rows = [r for r in old if r["solvents"] != ["EC"] * 4] + [row]
        by_n, de, _, check = dft_targets(rows, s_x)
        result[name] = {
            "e_li_hartree": row["e_li_hartree"],
            "e_complex_hartree": row["e_complex_hartree"],
            "e_bind_kjmol": row["e_bind_kjmol"],
            "e_bind_kcalmol": row["e_bind_kcalmol"],
            "e_bind_cp_kcalmol": row["e_bind_cp_kcalmol"],
            "delta_e4_kcalmol": round(de[4], 2),
            "e_bind_4_minus_0_kcalmol": round(row["e_bind_kcalmol"] - by_n[0]["e_bind_kcalmol"], 2),
            "delta_e_n_kcalmol": {n: round(v, 2) for n, v in sorted(de.items())},
            "mean_li_o_angstrom": round(float(np.mean([d["li_o_angstrom"] for d in row["li_o_carbonyl"]])), 4),
            "amendment_5_check": check,
        }
    result["same_level"] = abs(new["e_li_hartree"] - result["flat"]["e_li_hartree"]) < 1e-8
    return result


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    sub = ap.add_subparsers(dest="what", required=True)
    sub.add_parser("start")
    p = sub.add_parser("gate")
    p.add_argument("geometry", type=Path)
    p = sub.add_parser("evaluate")
    p.add_argument("geometry", type=Path)
    p.add_argument("single_point", type=Path)
    p.add_argument("--out", type=Path, default=HERE / "result.json")
    args = ap.parse_args()
    if args.what == "start":
        el, x = make_start()
        START.write_text(xyz_text(el, x))
        print(json.dumps({"flat": describe(split(stored()[0])[1]), "start": describe(x)}, indent=1))
        return
    if args.what == "gate":
        ok, out = gate(args.geometry)
    else:
        out = evaluate(args.geometry, args.single_point)
        ok = out["gate_passes"] and out["same_level"]
        args.out.write_text(json.dumps(out, indent=1) + "\n")
    print(json.dumps(out, indent=1))
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
