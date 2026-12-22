"""D3: M1's EMC–EMC pair energies against SAPT on contact pairs taken from M1's own liquid (README).

    python3 pairs_qm.py pick --root UNITCELLMD --frames FRAMES_DIR --out pairs.json          # numpy only
    tools/oracle/.venv/bin/python pairs_qm.py ff --root UNITCELLMD --pairs pairs.json --out ff.json
    bash tools/qm/run_psi4.sh studies/2026-12-21_m1-emc-pairs-qm/pairs_qm.py qm --pairs P --level sapt2+ --out Q.json
    python3 pairs_qm.py report --ff ff.json --qm qm_sapt2+.json --out result.json      # SAPT0 record: --qm qm_sapt0.json

`pick` reads the D2 frames (studies/2026-12-21_m1-emc-cohesion-terms). `qm` runs inside the Psi4 image with the
repository (this worktree) at /work and reuses `tools/qm/ai1_ladder.sapt`; it resumes, skipping pairs already done.
`report` gives README §4's reading only for SAPT2+/aug-cc-pVDZ on all 12 pairs; otherwise `reading` is null and
`reading_withheld` says why (the numbers are reported either way).
"""

from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "tools" / "qm"))
from ai1_common import KCAL_IN_KJ as KJ_PER_KCAL

V1 = Path("studies/2026-11-28_v1-viscosity-gk")
SEED = 20261221
N_PAIRS = 12
CONTACT_NM = 0.40  # closest heavy-atom distance that makes a pair a contact pair (sampling choice, README)
# SAPT2+/aug-cc-pVDZ against our CCSD(T)/CBS on S66 1, 4, 20, 44 (AI-1, tools/qm/results/ai1_s66.json): +0.6 to +8.1 %
SAPT2P_BAND = 0.10
READING_LEVEL = ("sapt2+", "aug-cc-pvdz")  # (level, basis) of README §4's reading, as `qm` records them


# --- pick (numpy) -----------------------------------------------------------------------------------------------------


def molecules(doc: dict) -> tuple[int, list[str]]:
    (comp,) = doc["components"]
    atoms = doc["molecule_types"][comp["molecule_type"]]["atoms"]
    return len(atoms), [a["element"] for a in atoms]


def pick(root: Path, frames: Path, out: Path, n_pairs: int = N_PAIRS, seed: int = SEED) -> list[dict]:
    """One contact pair per frame, from n_pairs distinct frames: a random molecule and a random partner among those whose
    closest heavy atom lies within CONTACT_NM (minimum image), partner shifted next to it."""
    rng = np.random.default_rng(seed)
    doc = json.loads((root / V1 / "packages" / "emc_s1_0p5.ucsys" / "system.json").read_text())
    n_at, elements = molecules(doc)
    heavy = np.array([e != "H" for e in elements])
    pool = [(f"emc_s{n}a", k) for n in "123" for k in range(11)]
    chosen = [pool[i] for i in rng.choice(len(pool), size=n_pairs, replace=False)]
    pairs = []
    for run, k in chosen:
        data = np.load(frames / f"{run}.npz")
        x, box, t = data["positions_nm"][k], np.diag(data["boxes_nm"][k]), float(data["times_ps"][k])
        mol = x.reshape(-1, n_at, 3)
        a = int(rng.integers(len(mol)))
        shifts = box * np.round((mol[:, 0] - mol[a, 0]) / box)
        others = mol - shifts[:, None, :]
        d = np.linalg.norm(mol[a][heavy][None, :, None] - others[:, heavy][:, None], axis=-1).min(axis=(1, 2))
        d[a] = np.inf
        partners = np.nonzero(d < CONTACT_NM)[0]
        b = int(rng.choice(partners))
        pairs.append({
            "id": f"{run}_t{t:.0f}_m{a}_m{b}", "run": run, "time_ps": t, "mol_a": a, "mol_b": b,
            "closest_heavy_nm": float(d[b]),
            "com_distance_nm": float(np.linalg.norm(others[b].mean(0) - mol[a].mean(0))),
            "contacts_of_a": len(partners), "elements": elements,
            "a_nm": mol[a].tolist(), "b_nm": others[b].tolist(),
        })  # fmt: skip
    out.write_text(json.dumps(pairs, indent=1) + "\n")
    return pairs


# --- ff (oracle venv) -------------------------------------------------------------------------------------------------


def ff(root: Path, pairs: list[dict], tmp: Path) -> list[dict]:
    """M1's pair energy split into Coulomb and LJ (kJ/mol): the isolated dimer minus both molecules alone, no cutoff."""
    sys.path.insert(0, str(root / "tools" / "oracle"))
    import oracle

    pkg = root / V1 / "packages" / "emc_s1_0p5.ucsys"
    doc = json.loads((pkg / "system.json").read_text())
    tops = {}
    for count in (1, 2):
        d = tmp / f"n{count}.ucsys"
        d.mkdir(parents=True, exist_ok=True)
        n_at, _ = molecules(doc)
        (comp,) = doc["components"]
        (d / "system.json").write_text(json.dumps({**doc, "components": [{**comp, "count": count}], "cell_nm": None,
                                                   "atom_count": count * n_at}))  # fmt: skip
        np.save(d / "positions.npy", np.zeros((count * n_at, 3)))
        tops[count] = oracle.molecular_system(oracle.load_topology(d))
    rows = []
    for p in pairs:
        a, b = np.array(p["a_nm"]), np.array(p["b_nm"])
        dimer = oracle.energy_terms(tops[2], np.vstack([a, b]))
        ea, eb = oracle.energy_terms(tops[1], a), oracle.energy_terms(tops[1], b)
        inter = {k: dimer[k] - ea[k] - eb[k] for k in ("coulomb", "lj", "lj14", "bond", "angle", "dihedral")}
        rows.append({"id": p["id"], "coulomb_kjmol": inter["coulomb"], "lj_kjmol": inter["lj"] + inter["lj14"],
                     "total_kjmol": inter["coulomb"] + inter["lj"] + inter["lj14"],
                     "bonded_check_kjmol": max(abs(inter[k]) for k in ("bond", "angle", "dihedral"))})  # fmt: skip
    return rows


# --- qm (Psi4 image) --------------------------------------------------------------------------------------------------


def qm(pairs: list[dict], level: str, threads: int, memory: str, out: Path, limit: int = 0) -> None:
    """Compute the pairs not yet in `out`; with limit > 0 stop after that many new ones, so the queue can interleave."""
    sys.path.insert(0, "/work/tools/qm")
    import ai1_ladder as lad
    import psi4

    psi4.set_num_threads(threads)
    psi4.set_memory(memory)
    out.parent.mkdir(parents=True, exist_ok=True)
    rows = json.loads(out.read_text()) if out.exists() else []
    done = {r["id"] for r in rows}
    new = 0
    for p in pairs:
        if p["id"] in done:
            continue
        if limit and new >= limit:
            break
        new += 1
        psi4.core.set_output_file(str(out.parent / f"{out.stem}_{p['id']}.out"), False)
        lines = ["0 1"] + [f"{e} {10 * x:.6f} {10 * y:.6f} {10 * z:.6f}" for e, (x, y, z) in zip(p["elements"], p["a_nm"])]
        lines += ["--", "0 1"] + [f"{e} {10 * x:.6f} {10 * y:.6f} {10 * z:.6f}" for e, (x, y, z) in
                                  zip(p["elements"], p["b_nm"])]  # fmt: skip
        dimer = psi4.geometry("\n".join(lines) + "\nunits angstrom\nsymmetry c1\nno_reorient\nno_com\n")
        res = lad.sapt(dimer, level)
        rows.append({"id": p["id"], "level": level, **res, "threads": threads, "psi4": psi4.__version__})
        out.write_text(json.dumps(rows, indent=1) + "\n")
        print(f"{p['id']}: {res['e_int_kcalmol']:.3f} kcal/mol ({res['wall_s']:.0f} s)", flush=True)


# --- report -----------------------------------------------------------------------------------------------------------


def mean_se(v) -> tuple[float, float]:
    a = np.asarray(v, dtype=float)
    return float(a.mean()), float(a.std(ddof=1) / math.sqrt(len(a)))


def report(ff_rows: list[dict], qm_rows: list[dict]) -> dict:
    """Totals and parts, M1 against SAPT (kJ/mol): Coulomb vs elst + ind, LJ vs exch + disp. Sum ratios over the pairs
    (weights pairs by their size) with a bootstrap-free SE from the per-pair differences."""
    q = {r["id"]: r for r in qm_rows}
    rows = []
    for f in ff_rows:
        if f["id"] not in q:
            continue
        s = q[f["id"]]
        rows.append({
            "id": f["id"],
            "m1": {"total": f["total_kjmol"], "coulomb": f["coulomb_kjmol"], "lj": f["lj_kjmol"]},
            "qm": {"total": s["e_int_kcalmol"] * KJ_PER_KCAL,
                   "elst_ind": (s["elst_kcalmol"] + s["ind_kcalmol"]) * KJ_PER_KCAL,
                   "exch_disp": (s["exch_kcalmol"] + s["disp_kcalmol"]) * KJ_PER_KCAL,
                   "elst": s["elst_kcalmol"] * KJ_PER_KCAL, "ind": s["ind_kcalmol"] * KJ_PER_KCAL,
                   "exch": s["exch_kcalmol"] * KJ_PER_KCAL, "disp": s["disp_kcalmol"] * KJ_PER_KCAL},
        })  # fmt: skip
    out = {"pairs": rows, "n": len(rows), "level": qm_rows[0]["level"] if qm_rows else None}
    for m1_key, qm_key in (("total", "total"), ("coulomb", "elst_ind"), ("lj", "exch_disp")):
        m = np.array([r["m1"][m1_key] for r in rows])
        x = np.array([r["qm"][qm_key] for r in rows])
        diff = mean_se(m - x) if len(rows) > 1 else (float((m - x).mean()), float("nan"))
        out[f"{m1_key}_vs_{qm_key}"] = {
            "m1_mean_kjmol": float(m.mean()), "qm_mean_kjmol": float(x.mean()),
            "sum_ratio": float(m.sum() / x.sum()), "mean_difference_kjmol": diff,
        }  # fmt: skip
    t = out["total_vs_total"]
    se_ratio = t["mean_difference_kjmol"][1] / abs(t["qm_mean_kjmol"]) if len(rows) > 1 else float("nan")
    why = withheld(rows, q)
    out["reading"] = None if why else reading(t["sum_ratio"], se_ratio)
    if why:
        out["reading_withheld"] = why
    return out


def withheld(rows: list[dict], q: dict) -> str | None:
    """Why README §4's reading does not apply, or None. It counts only for SAPT2+/aug-cc-pVDZ (READING_LEVEL) on all
    N_PAIRS pairs, and every QM row used must say so; the numbers are reported either way (#105)."""
    levels = sorted({(str(q[r["id"]].get("level")).lower(), str(q[r["id"]].get("basis")).lower()) for r in rows})
    problems = []
    if len(rows) != N_PAIRS:
        problems.append(f"{len(rows)} of {N_PAIRS} pairs")
    if rows and levels != [READING_LEVEL]:
        problems.append("level " + ", ".join("/".join(lv) for lv in levels))
    if not problems:
        return None
    return f"no reading: {'; '.join(problems)}; README §4 reads only SAPT2+/aug-cc-pVDZ on all {N_PAIRS} pairs"


def reading(ratio: float, se: float) -> str:
    """README §4: 'overbinds' / 'underbinds' only beyond both 2 SE and SAPT2+/aDZ's S66 band; otherwise 'agrees'."""
    margin = max(2 * se, SAPT2P_BAND)
    if ratio - 1 > margin:
        return "M1 overbinds the pairs"
    if 1 - ratio > margin:
        return "M1 underbinds the pairs"
    return "M1 agrees with SAPT2+ within the band"


def main() -> int:
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("pick")
    p.add_argument("--root", type=Path, required=True)
    p.add_argument("--frames", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    f = sub.add_parser("ff")
    f.add_argument("--root", type=Path, required=True)
    f.add_argument("--pairs", type=Path, required=True)
    f.add_argument("--out", type=Path, required=True)
    q = sub.add_parser("qm")
    q.add_argument("--pairs", type=Path, required=True)
    q.add_argument("--level", default="sapt2+")
    q.add_argument("--threads", type=int, default=12)
    q.add_argument("--memory", default="16 GB")
    q.add_argument("--out", type=Path, required=True)
    q.add_argument("--limit", type=int, default=0, help="at most this many new pairs (0: all)")
    r = sub.add_parser("report")
    r.add_argument("--ff", type=Path, required=True)
    r.add_argument("--qm", type=Path, required=True)
    r.add_argument("--out", type=Path, required=True)
    a = ap.parse_args()
    if a.cmd == "pick":
        for pr in pick(a.root, a.frames, a.out):
            print(pr["id"], f"closest heavy {pr['closest_heavy_nm']:.3f} nm, COM {pr['com_distance_nm']:.3f} nm")
    elif a.cmd == "ff":
        import tempfile

        with tempfile.TemporaryDirectory() as tmp:
            rows = ff(a.root, json.loads(a.pairs.read_text()), Path(tmp))
        a.out.write_text(json.dumps(rows, indent=1) + "\n")
        for r_ in rows:
            print(r_["id"], f"coul {r_['coulomb_kjmol']:.2f} lj {r_['lj_kjmol']:.2f} total {r_['total_kjmol']:.2f}")
    elif a.cmd == "qm":
        qm(json.loads(a.pairs.read_text()), a.level, a.threads, a.memory, a.out, a.limit)
    else:
        res = report(json.loads(a.ff.read_text()), json.loads(a.qm.read_text()))
        a.out.write_text(json.dumps(res, indent=1) + "\n")
        print(json.dumps({k: v for k, v in res.items() if k != "pairs"}, indent=1))
        if res["reading"] is None:
            print(res["reading_withheld"], file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
