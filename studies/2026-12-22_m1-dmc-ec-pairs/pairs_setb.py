"""Set B, home part (LRZ-21): M1's DMC–DMC and EC–EC contact pairs from liquid runs, picked by D3's rule (README).

    ucmd-analysis/.venv/bin/python pairs_setb.py pick --root UNITCELLMD --out OUT          # numpy + h5py
    tools/oracle/.venv/bin/python   pairs_setb.py ff   --root UNITCELLMD --out OUT          # OpenMM (oracle)
    bash tools/qm/run_psi4.sh studies/2026-12-22_m1-dmc-ec-pairs/pairs_setb.py qm --pairs P --level sapt2+ --limit 1 --out Q
    python3 pairs_setb.py report --ff OUT/ff_dmc.json --qm Q --out result.json
    python3 pairs_setb.py table --dmc OUT/result_sapt2+_dmc.json --ec OUT/result_sapt2+_ec.json --out OUT/h3.json

D3 (`../2026-12-21_m1-emc-pairs-qm/pairs_qm.py`) is imported, not copied or changed: its contact cut, pair count, reading
band and `report` are used as they are. What is new here is generalised: any solvent run with whole molecules, an atom map
from the run's package to the model's package (EC: LigParGen order → Caleman order), the improper term in the bonded
check, and the geometry text with its hash for the cluster sets. `table` puts the two `report` results into README §5's
table; it reads no energy itself.
"""

from __future__ import annotations

import argparse
import hashlib
import importlib.util
import itertools
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
_spec = importlib.util.spec_from_file_location("d3_pairs_qm", HERE.parent / "2026-12-21_m1-emc-pairs-qm" / "pairs_qm.py")
d3 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(d3)

CONTACT_NM = d3.CONTACT_NM  # 0.40 nm, D3's sampling choice
N_PAIRS = d3.N_PAIRS  # 12
SEED = 20261222  # D3's rule: the study's date (proposal pending the author, README §3)

DMC_STUDY = Path("studies/2026-11-17_solvent-densities-tail-on")
EC_STUDY = Path("studies/2026-11-20_ec-opls-test")
SOLVENTS = {
    "dmc": {
        "stream": 0, "molecule": "DMC",
        "trajectory": DMC_STUDY / "runs/dmc_pure/T25C/out/trajectory.h5",
        "run_package": DMC_STUDY / "systems/dmc_pure/minimized.ucsys",
        "window_ps": 250.0,  # second half of the 500 ps run, the study's own averaging window (INDEX.md)
        "models": {"m1": DMC_STUDY / "systems/dmc_pure/minimized.ucsys"},  # M1's DMC is the run's (LigParGen)
    },
    "ec": {
        "stream": 1, "molecule": "EC",
        "trajectory": EC_STUDY / "runs/ec_ligpargen_1000/T39C/out/trajectory.h5",
        "run_package": EC_STUDY / "systems/ec_ligpargen_1000/minimized.ucsys",
        "window_ps": 500.0,  # 0.5–2 ns, the study's own averaging window (README)
        "models": {"m1": EC_STUDY / "systems/ec_oplsaa_1000/minimized.ucsys",  # Caleman 2012, M1's EC (ADR 0014)
                   "m0": EC_STUDY / "systems/ec_ligpargen_1000/minimized.ucsys"},  # LigParGen, the run's own EC
    },
}  # fmt: skip
FF_FILES = {("dmc", "m1"): "ff_dmc.json", ("ec", "m1"): "ff_ec.json", ("ec", "m0"): "ff_ec_m0.json"}

# Spherical basis functions per element: aug-cc-pVDZ H [3s2p], C/O [4s3p2d]; aug-cc-pVTZ H [4s3p2d], C/O [5s4p3d2f]
NBF_PER_ELEMENT = {"aug-cc-pvdz": {"H": 9, "C": 23, "O": 23}, "aug-cc-pvtz": {"H": 23, "C": 46, "O": 46}}


def nbf(elements: list[str], basis: str) -> int:
    return sum(NBF_PER_ELEMENT[basis][e] for e in elements)


def xyz_text(elements, a_nm, b_nm) -> str:
    """Two fragments in Å, as D3's qm builds them and as the cluster sets want them (tools/qm/slurm, set format)."""
    lines = ["0 1"] + [f"{e} {10 * x:.6f} {10 * y:.6f} {10 * z:.6f}" for e, (x, y, z) in zip(elements, a_nm)]
    lines += ["--", "0 1"] + [f"{e} {10 * x:.6f} {10 * y:.6f} {10 * z:.6f}" for e, (x, y, z) in zip(elements, b_nm)]
    return "\n".join(lines) + "\n"


def sha256(text: str) -> str:
    return hashlib.sha256(text.encode()).hexdigest()


# --- pick (numpy, h5py) -----------------------------------------------------------------------------------------------


def pick_pairs(traj: Path, doc: dict, molecule: str, window_ps: float, rng: np.random.Generator, solvent: str,
               n_pairs: int = N_PAIRS) -> list[dict]:  # fmt: skip
    """D3's pick for one solvent: n_pairs distinct frames at t ≥ window_ps, chosen at random; in each a random molecule
    and a random partner whose closest heavy atom lies within CONTACT_NM (minimum image), shifted next to it."""
    import h5py

    (comp,) = doc["components"]
    if comp["molecule_type"] != molecule:
        raise ValueError(f"package holds {comp['molecule_type']}, expected {molecule}")
    elements = [a["element"] for a in doc["molecule_types"][molecule]["atoms"]]
    n_at = len(elements)
    heavy = np.array([e != "H" for e in elements])
    with h5py.File(traj, "r") as fh:
        times = fh["particles/all/position/time"][()]
        pool = np.nonzero(times >= window_ps - 1e-6)[0]
        if len(pool) < n_pairs:
            raise ValueError(f"{traj}: {len(pool)} frames at t ≥ {window_ps} ps, need {n_pairs}")
        chosen = [int(pool[i]) for i in rng.choice(len(pool), size=n_pairs, replace=False)]
        frames = {k: (np.asarray(fh["particles/all/position/value"][k], dtype=np.float64),
                      np.asarray(fh["particles/all/box/edges/value"][k], dtype=np.float64)) for k in chosen}  # fmt: skip
    pairs = []
    for n, k in enumerate(chosen, start=1):
        x, edges = frames[k]
        if not np.allclose(edges, np.diag(np.diag(edges))):
            raise ValueError("only rectangular boxes")
        box = np.diag(edges)
        mol = x.reshape(-1, n_at, 3)
        extent = np.linalg.norm(mol - mol[:, :1], axis=-1).max()
        if extent >= box.min() / 2:
            raise ValueError(f"frame {k}: molecules are not whole (extent {extent:.3f} nm)")
        a = int(rng.integers(len(mol)))
        shifts = box * np.round((mol[:, 0] - mol[a, 0]) / box)
        others = mol - shifts[:, None, :]
        d = np.linalg.norm(mol[a][heavy][None, :, None] - others[:, heavy][:, None], axis=-1).min(axis=(1, 2))
        d[a] = np.inf
        partners = np.nonzero(d < CONTACT_NM)[0]
        if len(partners) == 0:
            raise ValueError(f"frame {k}: molecule {a} has no contact partner")
        b = int(rng.choice(partners))
        t = float(times[k])
        text = xyz_text(elements, mol[a], others[b])
        pairs.append({
            "point": f"{solvent}-{n:02d}", "id": f"{solvent}_t{t:.0f}_m{a}_m{b}", "solvent": solvent,
            "frame_index": k, "time_ps": t, "mol_a": a, "mol_b": b,
            "closest_heavy_nm": float(d[b]),
            "com_distance_nm": float(np.linalg.norm(others[b].mean(0) - mol[a].mean(0))),
            "contacts_of_a": len(partners), "box_nm": box.tolist(), "elements": elements,
            "a_nm": mol[a].tolist(), "b_nm": others[b].tolist(), "xyz": text, "xyz_sha256": sha256(text),
        })  # fmt: skip
    return pairs


def pick(root: Path, out: Path, seed: int = SEED) -> dict[str, list[dict]]:
    out.mkdir(parents=True, exist_ok=True)
    result = {}
    for solvent, cfg in SOLVENTS.items():
        doc = json.loads((root / cfg["run_package"] / "system.json").read_text())
        rng = np.random.default_rng([seed, cfg["stream"]])
        pairs = pick_pairs(root / cfg["trajectory"], doc, cfg["molecule"], cfg["window_ps"], rng, solvent)
        for p in pairs:
            p["source"] = {"trajectory": str(cfg["trajectory"]), "package": str(cfg["run_package"]), "seed": [seed, cfg["stream"]]}
        (out / f"pairs_{solvent}.json").write_text(json.dumps(pairs, indent=1) + "\n")
        xyz = out / "xyz" / solvent
        xyz.mkdir(parents=True, exist_ok=True)
        for p in pairs:
            (xyz / f"{p['point']}.xyz").write_text(p["xyz"])
        (xyz / "points.txt").write_text("".join(p["point"] + "\n" for p in pairs))
        result[solvent] = pairs
    return result


# --- atom maps and model identity -------------------------------------------------------------------------------------


def _bond_set(mt: dict) -> set[frozenset]:
    return {frozenset(b["atoms"]) for b in mt["bonds"]}


def atom_maps(src: dict, dst: dict) -> list[list[int]]:
    """All maps m with dst atom j = src atom m[j] that keep elements and bonds; the identity first if it is one.
    Coordinates in src order go to dst order as x[m]."""
    se, de = [a["element"] for a in src["atoms"]], [a["element"] for a in dst["atoms"]]
    if sorted(se) != sorted(de) or len(src["bonds"]) != len(dst["bonds"]):
        raise ValueError("not the same molecule")
    sb_, db = _bond_set(src), _bond_set(dst)
    groups = sorted(set(de))
    d_idx = {e: [j for j, x in enumerate(de) if x == e] for e in groups}
    s_idx = {e: [i for i, x in enumerate(se) if x == e] for e in groups}
    maps = []
    for choice in itertools.product(*(itertools.permutations(s_idx[e]) for e in groups)):
        m = [0] * len(de)
        for e, perm in zip(groups, choice):
            for j, i in zip(d_idx[e], perm):
                m[j] = i
        if {frozenset((m[i], m[j])) for i, j in (tuple(b) for b in db)} == sb_:
            maps.append(m)
    if not maps:
        raise ValueError("not the same molecule: no map keeps the bonds")
    ident = list(range(len(de)))
    if ident in maps:
        maps.remove(ident)
        maps.insert(0, ident)
    return maps


def model_sha256(doc: dict, molecule: str) -> str:
    """Hash of everything that sets a molecule's energy: its molecule type (without description), the LJ of the types it
    uses, and the force field's rules (without their name)."""
    mt = {k: v for k, v in doc["molecule_types"][molecule].items() if k != "description"}
    ff = doc["forcefield"]
    types = sorted({a["type"] for a in mt["atoms"]})
    rules = {k: v for k, v in ff.items() if k not in ("name", "atom_types", "pair_overrides")}
    overrides = [o for o in ff.get("pair_overrides", []) if set(o["types"]) <= set(types)]
    blob = {"molecule_type": mt, "atom_types": {t: ff["atom_types"][t] for t in types}, "rules": rules,
            "pair_overrides": overrides}  # fmt: skip
    return sha256(json.dumps(blob, sort_keys=True))


# --- ff (oracle venv) -------------------------------------------------------------------------------------------------

INTER = ("coulomb", "lj", "lj14", "bond", "angle", "dihedral", "improper")


def ff_rows(root: Path, src_mt: dict, model_doc: dict, molecule: str, pairs: list[dict], tmp: Path) -> list[dict]:
    """M1's pair energy split into Coulomb and LJ (kJ/mol), as D3: the isolated dimer minus both molecules alone, no
    cutoff. Coordinates (src order) are mapped to the model's atom order; the first map gives the values, all maps the
    spread."""
    sys.path.insert(0, str(root / "tools" / "oracle"))
    import oracle

    mt = model_doc["molecule_types"][molecule]
    maps = atom_maps(src_mt, mt)
    n_at = len(mt["atoms"])
    tops = {}
    for count in (1, 2):
        d = tmp / f"n{count}.ucsys"
        d.mkdir(parents=True, exist_ok=True)
        doc = {**model_doc, "components": [{"molecule_type": molecule, "count": count}],
               "molecule_types": {molecule: mt}, "cell_nm": None, "atom_count": count * n_at}  # fmt: skip
        (d / "system.json").write_text(json.dumps(doc))
        np.save(d / "positions.npy", np.zeros((count * n_at, 3)))
        tops[count] = oracle.molecular_system(oracle.load_topology(d))

    def inter(a: np.ndarray, b: np.ndarray) -> dict:
        dimer = oracle.energy_terms(tops[2], np.vstack([a, b]))
        ea, eb = oracle.energy_terms(tops[1], a), oracle.energy_terms(tops[1], b)
        return {k: dimer[k] - ea[k] - eb[k] for k in INTER}

    rows = []
    for p in pairs:
        a, b = np.array(p["a_nm"]), np.array(p["b_nm"])
        if [src_mt["atoms"][i]["element"] for i in range(n_at)] != p["elements"]:
            raise ValueError(f"{p['id']}: elements differ from the run's molecule type")
        totals, first = [], None
        for m in maps:
            e = inter(a[m], b[m])
            totals.append(e["coulomb"] + e["lj"] + e["lj14"])
            first = first or e
        rows.append({
            "id": p["id"], "point": p.get("point"), "coulomb_kjmol": first["coulomb"],
            "lj_kjmol": first["lj"] + first["lj14"], "total_kjmol": first["coulomb"] + first["lj"] + first["lj14"],
            "bonded_check_kjmol": max(abs(first[k]) for k in ("bond", "angle", "dihedral", "improper")),
            "map_spread_kjmol": float(max(totals) - min(totals)), "n_maps": len(maps),
        })  # fmt: skip
    return rows


def ff(root: Path, out: Path) -> dict:
    import tempfile

    summary = {}
    for (solvent, model), name in FF_FILES.items():
        cfg = SOLVENTS[solvent]
        run_doc = json.loads((root / cfg["run_package"] / "system.json").read_text())
        model_doc = json.loads((root / cfg["models"][model] / "system.json").read_text())
        pairs = json.loads((out / f"pairs_{solvent}.json").read_text())
        with tempfile.TemporaryDirectory() as tmp:
            rows = ff_rows(root, run_doc["molecule_types"][cfg["molecule"]], model_doc, cfg["molecule"], pairs, Path(tmp))
        meta = {"model": model, "package": str(cfg["models"][model]), "model_sha256": model_sha256(model_doc, cfg["molecule"]),
                "forcefield": model_doc["forcefield"]["name"]}  # fmt: skip
        for r in rows:
            r.update(meta)
        (out / name).write_text(json.dumps(rows, indent=1) + "\n")
        means = {k: float(np.mean([r[k] for r in rows])) for k in ("total_kjmol", "coulomb_kjmol", "lj_kjmol")}
        summary[name] = {**meta, **means, "n": len(rows),
                         "bonded_check_max_kjmol": max(r["bonded_check_kjmol"] for r in rows),
                         "map_spread_max_kjmol": max(r["map_spread_kjmol"] for r in rows)}  # fmt: skip
    return summary


# --- qm (Psi4 image) --------------------------------------------------------------------------------------------------


def qm(pairs: list[dict], level: str, threads: int, memory: str, out: Path, limit: int = 0) -> None:
    """D3's qm on the stored geometry text: computes the pairs not yet in `out`, at most `limit` of them (0: all), and
    records the geometry hash, so that home and cluster results can be matched."""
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
        if sha256(p["xyz"]) != p["xyz_sha256"]:
            raise ValueError(f"{p['id']}: geometry text does not match its hash")
        psi4.core.set_output_file(str(out.parent / f"{out.stem}_{p['id']}.out"), False)
        dimer = psi4.geometry(p["xyz"] + "units angstrom\nsymmetry c1\nno_reorient\nno_com\n")
        res = lad.sapt(dimer, level)
        rows.append({"id": p["id"], "point": p["point"], "xyz_sha256": p["xyz_sha256"], "level": level, **res,
                     "threads": threads, "psi4": psi4.__version__})  # fmt: skip
        out.write_text(json.dumps(rows, indent=1) + "\n")
        print(f"{p['id']}: {res['e_int_kcalmol']:.3f} kcal/mol ({res['wall_s']:.0f} s)", flush=True)


# --- table (README §5) ------------------------------------------------------------------------------------------------

# README §5's table, unchanged: its rows and their meaning for H3 (PLAN.md §8)
H3_ROWS = {
    "dmc_lj": ("overbinds, mainly in the LJ part", "agrees",
               "the linear carbonates' LJ terms are the first suspect"),
    "dmc_coulomb": ("overbinds, mainly in the Coulomb part", "agrees",
                    "the charges of the linear carbonates are the first suspect"),
    "both_overbind": ("overbinds", "overbinds",
                      "pair energies do not explain why only the linear carbonates are wrong"),
    "dmc_agrees": ("agrees", "either",
                   "pair energies do not explain the excess cohesion; look at many-body effects and structure"),
}  # fmt: skip
# D3's reading texts (pairs_qm.py, reading) as the words of README §5's table
VERDICTS = {"M1 overbinds the pairs": "overbinds", "M1 underbinds the pairs": "underbinds",
            "M1 agrees with SAPT2+ within the band": "agrees"}  # fmt: skip
PARTS = {"total": "total_vs_total", "coulomb": "coulomb_vs_elst_ind", "lj": "lj_vs_exch_disp"}


def solvent_summary(res: dict) -> dict:
    """One solvent's `report` result in the terms of README §5: its reading, and per part (total, Coulomb against
    elst + ind, LJ against exch + disp) the sum ratio and M1 − SAPT per pair (mean, SE; kJ/mol; negative where M1 binds
    more). The Coulomb and LJ differences add up to the total one, so each part's share of it is given too."""
    reading = res.get("reading")
    out = {"n": res["n"], "level": res["level"], "reading": reading, "verdict": VERDICTS.get(reading)}
    if reading is None:
        out["reading_withheld"] = res.get("reading_withheld", "no reading in the report")
    total = res[PARTS["total"]]["mean_difference_kjmol"][0]
    for part, key in PARTS.items():
        c = res[key]
        mean, se = c["mean_difference_kjmol"]
        out[part] = {"sum_ratio": c["sum_ratio"], "m1_minus_sapt_kjmol": [mean, se],
                     "share_of_total_difference": mean / total if total else None}  # fmt: skip
    return out


def h3_table(dmc_res: dict, ec_res: dict) -> dict:
    """README §5: the row of its table that the DMC and EC readings fall into, with its meaning for H3.

    The row is left open (`row` null, `row_open` says why) when a reading is missing, when the pair of readings is not a
    row of the table, and when DMC overbinds while EC agrees: README §5 splits that case by the part that carries DMC's
    excess ("mainly in the LJ part" or "mainly in the Coulomb part") without saying how that is decided, and D3 §4
    reports the parts without a band. Then both candidate rows and the parts' numbers are given, and the author chooses.
    """
    dmc, ec = solvent_summary(dmc_res), solvent_summary(ec_res)
    out = {"source": "studies/2026-12-22_m1-dmc-ec-pairs/README.md §5", "dmc": dmc, "ec": ec, "row": None}
    missing = [name for name, s in (("DMC", dmc), ("EC", ec)) if s["verdict"] is None]
    d, e = dmc["verdict"], ec["verdict"]
    if missing:
        why = "; ".join(f"{name}: {s['reading_withheld']}" for name, s in (("DMC", dmc), ("EC", ec)) if name in missing)
        out["row_open"] = f"no reading for {' and '.join(missing)} ({why})"
    elif d == "agrees":
        out["row"] = "dmc_agrees"
    elif d == "overbinds" and e == "overbinds":
        out["row"] = "both_overbind"
    elif d == "overbinds" and e == "agrees":
        out["candidates"] = {k: H3_ROWS[k][2] for k in ("dmc_lj", "dmc_coulomb")}
        c, lj = dmc["coulomb"], dmc["lj"]
        out["row_open"] = (
            "DMC overbinds and EC agrees: README §5 splits this case by the part that carries DMC's excess ('mainly'), "
            "and does not say how that is decided; the author chooses. DMC, M1 − SAPT per pair: Coulomb "
            f"{c['m1_minus_sapt_kjmol'][0]:.2f} ± {c['m1_minus_sapt_kjmol'][1]:.2f}, LJ {lj['m1_minus_sapt_kjmol'][0]:.2f} "
            f"± {lj['m1_minus_sapt_kjmol'][1]:.2f} kJ/mol"
        )
    else:
        out["row_open"] = f"DMC {d}, EC {e}: not a row of README §5's table"
    if out["row"]:
        out["dmc_column"], out["ec_column"], out["meaning"] = H3_ROWS[out["row"]]
    return out


# --- main -------------------------------------------------------------------------------------------------------------


def main() -> int:
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    for name in ("pick", "ff"):
        s = sub.add_parser(name)
        s.add_argument("--root", type=Path, required=True, help="the checkout that holds the runs")
        s.add_argument("--out", type=Path, required=True, help="the run folder of this study")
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
    t = sub.add_parser("table", help="README §5's table from the two SAPT2+ `report` results")
    t.add_argument("--dmc", type=Path, required=True, help="`report` result of the DMC pairs")
    t.add_argument("--ec", type=Path, required=True, help="`report` result of the EC pairs (M1's EC)")
    t.add_argument("--out", type=Path, required=True)
    a = ap.parse_args()
    if a.cmd == "pick":
        for pairs in pick(a.root, a.out).values():
            for p in pairs:
                print(p["point"], p["id"], f"closest heavy {p['closest_heavy_nm']:.3f} nm, COM {p['com_distance_nm']:.3f} nm,",
                      f"NBF aDZ {nbf(2 * p['elements'], 'aug-cc-pvdz')} aTZ {nbf(2 * p['elements'], 'aug-cc-pvtz')}")  # fmt: skip
    elif a.cmd == "ff":
        print(json.dumps(ff(a.root, a.out), indent=1))
    elif a.cmd == "qm":
        qm(json.loads(a.pairs.read_text()), a.level, a.threads, a.memory, a.out, a.limit)
    elif a.cmd == "table":
        res = h3_table(json.loads(a.dmc.read_text()), json.loads(a.ec.read_text()))
        res["inputs"] = {"dmc": str(a.dmc), "ec": str(a.ec)}
        a.out.write_text(json.dumps(res, indent=1, ensure_ascii=False) + "\n")
        print(json.dumps(res, indent=1, ensure_ascii=False))
    else:
        res = d3.report(json.loads(a.ff.read_text()), json.loads(a.qm.read_text()))
        a.out.write_text(json.dumps(res, indent=1) + "\n")
        print(json.dumps({k: v for k, v in res.items() if k != "pairs"}, indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
