"""BW-3: is M1's excess cohesion of DMC and EMC a pair term or a many-body term? (README)

    PY=ucmd-analysis/.venv/bin/python; ORACLE=tools/oracle/.venv/bin/python; S=studies/2026-12-31_bw3-pairs-trimers
    $PY     $S/bw3.py design                                                    # sample sizes from the 12 + 12 old pairs
    $PY     $S/bw3.py pick     --root UNITCELLMD --frames D2_FRAMES             # -> geometries/ (no energy is read)
    $ORACLE $S/bw3.py ff       --root UNITCELLMD --out OUT                      # M1's energies of the new pairs
    $ORACLE $S/bw3.py model-e3 --root UNITCELLMD --models PACKAGES --out OUT    # E3 of M1, R0 and R1
    bash tools/qm/run_psi4.sh studies/2026-12-22_m1-dmc-ec-pairs/pairs_setb.py qm --pairs $S/geometries/pairs_dmc.json ...
    bash tools/qm/run_psi4.sh $S/bw3.py qm3 --trimers $S/geometries/trimers_dmc.json --level mp2-adz --limit 1 --out Q
    UCMD_PSI4_IMAGE=ucmd-psi4:1.9.1-d3 bash tools/qm/run_psi4.sh $S/bw3.py atm --trimers ... --out A
    $PY     $S/bw3.py report-pairs   --solvent dmc --ff ... --qm ... --out R    # README §4
    $PY     $S/bw3.py report-trimers --solvent dmc --qm ... --atm ... --model ... --out R   # README §7

The pair part reuses D3 (`../2026-12-21_m1-emc-pairs-qm/pairs_qm.py`) and set B (`../2026-12-22_m1-dmc-ec-pairs/
pairs_setb.py`) unchanged: contact cut, pick, geometry text, QM level, estimator and band. New here: the planned sample
sizes, the pick from two DMC runs, the trimers and their three-body energy

    E3 = E(ABC) - E(AB) - E(AC) - E(BC) + E(A) + E(B) + E(C),

every term in the trimer's basis (counterpoise). Units: nm and kJ/mol in the files, bohr and hartree inside ATM and Psi4.
"""

from __future__ import annotations

import argparse
import importlib.util
import json
import math
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]


def _load(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


sb = _load("setb_pairs", HERE.parent / "2026-12-22_m1-dmc-ec-pairs" / "pairs_setb.py")
d3 = sb.d3
KCAL = d3.KJ_PER_KCAL
GEOMETRIES = HERE / "geometries"

SEED = 20261231  # the studies' rule: the study's date
PLAN = {
    "dmc": 48,
    "emc": 16,
}  # new pairs that carry the reading (README §3; the author may change it BEFORE the first job)
PICKED = {"dmc": 48, "emc": 24}  # picked in random order, so the first n of a list are a valid sample of n
CONTACT_NM = d3.CONTACT_NM  # 0.40 nm, D3's cut, also for the trimers

DMC_RUNS = {"a": sb.SOLVENTS["dmc"]["trajectory"],  # set B's run
            "b": Path("studies/2026-11-29_engine-rerun/runs/2026-11-17_solvent-densities-tail-on/dmc_pure/T25C/out/"
                      "trajectory.h5")}  # fmt: skip
DMC_PACKAGE = sb.SOLVENTS["dmc"]["run_package"]
DMC_WINDOW_PS = sb.SOLVENTS["dmc"]["window_ps"]
EMC_PACKAGE = d3.V1 / "packages" / "emc_s1_0p5.ucsys"
EMC_RUNS = ("emc_s1a", "emc_s2a", "emc_s3a")
OLD = {"emc": HERE.parent / "2026-12-21_m1-emc-pairs-qm" / "result.json",
       "dmc": HERE.parent / "2026-12-22_m1-dmc-ec-pairs" / "result.json"}  # fmt: skip


# --- design: sample sizes ---------------------------------------------------------------------------------------------

CHI2_11 = (3.816, 21.920)  # 2.5 % and 97.5 % points of chi-square with 11 degrees of freedom (12 pairs)


def old_report(solvent: str) -> dict:
    """The committed report of the 12 old pairs (D3 for EMC, set B for DMC)."""
    doc = json.loads(OLD[solvent].read_text())
    return doc if solvent == "emc" else doc["readings"]["dmc"]


def phi(z: float) -> float:
    return 0.5 * (1 + math.erf(z / math.sqrt(2)))


def p_overbinds(rho: float, s: float, n: int) -> float:
    """Chance that n pairs read 'overbinds' (rho_hat - 1 > max(2 SE, 0.10)) if the true ratio is rho (normal rho_hat)."""
    se = s / math.sqrt(n)
    return 1 - phi((1 + max(2 * se, d3.SAPT2P_BAND) - rho) / se)


def p_overbinds_pooled(rho: float, s: float, n_new: int, rho_old: float, n_old: int = 12) -> float:
    """The same for the pooled set, given that its first n_old pairs are already known to give rho_old."""
    n = n_old + n_new
    need = 1 + max(2 * s / math.sqrt(n), d3.SAPT2P_BAND)
    return 1 - phi(((n * need - n_old * rho_old) / n_new - rho) * math.sqrt(n_new) / s)


def design(solvent: str, sizes=(12, 16, 24, 36, 48)) -> dict:
    """Per-pair scatter s of the old pairs in D3's estimator (SE = s / sqrt(n)), and what n new pairs would give."""
    rows = old_report(solvent)["pairs"]
    m1, qm = (np.array([r[k]["total"] for r in rows]) for k in ("m1", "qm"))
    n = len(rows)
    s = float((m1 - qm).std(ddof=1) / abs(qm.mean()))
    lo, hi = (s * math.sqrt((n - 1) / c) for c in reversed(CHI2_11))
    rho = float(m1.sum() / qm.sum())
    need = (2 * s / d3.SAPT2P_BAND) ** 2
    return {
        "solvent": solvent, "n_old": n, "rho_old": rho, "s": s, "s_95": [lo, hi],
        "n_for_2se_0p10": math.ceil(need), "n_for_2se_0p10_95": [math.ceil((2 * x / d3.SAPT2P_BAND) ** 2) for x in (lo, hi)],
        "options": [{
            "n_new": k, "two_se": 2 * s / math.sqrt(k), "two_se_pooled": 2 * s / math.sqrt(k + n),
            "margin": max(2 * s / math.sqrt(k), d3.SAPT2P_BAND),
            "p_overbinds_if_rho_old": p_overbinds(rho, s, k), "p_overbinds_if_1p10": p_overbinds(1.10, s, k),
            "p_overbinds_if_1": p_overbinds(1.0, s, k),
            "p_overbinds_pooled_if_1": p_overbinds_pooled(1.0, s, k, rho, n)} for k in sizes],
    }  # fmt: skip


# --- pick -------------------------------------------------------------------------------------------------------------


def old_ids(solvent: str) -> set[str]:
    return {r["id"] for r in old_report(solvent)["pairs"]}


def swapped(pair_id: str) -> str:
    head, a, b = pair_id.rsplit("_", 2)
    return f"{head}_{b}_{a}"


def finish(p: dict, point: str) -> dict:
    """Set B's geometry text and hash, so that set B's qm takes the pair, and the name within this study."""
    text = sb.xyz_text(p["elements"], p["a_nm"], p["b_nm"])
    return {**p, "point": point, "xyz": text, "xyz_sha256": sb.sha256(text)}


def pick_dmc(root: Path, n: int = PICKED["dmc"], seed: int = SEED) -> list[dict]:
    """Set B's pick (D3's rule) on two independent DMC runs, n/2 distinct frames each, alternating a, b, a, b, ..."""
    doc = json.loads((root / DMC_PACKAGE / "system.json").read_text())
    sets = []
    for k, (run, traj) in enumerate(DMC_RUNS.items()):
        rng = np.random.default_rng([seed, k])
        pairs = sb.pick_pairs(root / traj, doc, "DMC", DMC_WINDOW_PS, rng, "dmc", n_pairs=n // 2)
        clash = [p["id"] for p in pairs if run == "a" and {p["id"], swapped(p["id"])} & old_ids("dmc")]
        if clash:
            raise ValueError(f"already in set B: {clash}")
        sets.append(
            [
                {
                    **p,
                    "id": p["id"].replace("dmc_", f"dmc_{run}_"),
                    "run": run,
                    "source": {"trajectory": str(traj), "package": str(DMC_PACKAGE), "seed": [seed, k]},
                }
                for p in pairs
            ]
        )
    order = [p for both in zip(*sets) for p in both]
    return [finish(p, f"dmc2-{i:02d}") for i, p in enumerate(order, 1)]


def pick_emc(root: Path, frames: Path, n: int = PICKED["emc"], seed: int = SEED) -> list[dict]:
    """D3's pick, unchanged, with this study's seed: n distinct frames of D2's 33."""
    import tempfile

    with tempfile.TemporaryDirectory() as tmp:
        pairs = d3.pick(root, frames, Path(tmp) / "pairs.json", n_pairs=n, seed=seed)
    clash = [p["id"] for p in pairs if {p["id"], swapped(p["id"])} & old_ids("emc")]
    if clash:
        raise ValueError(f"already in D3: {clash}")
    src = {"frames": "studies/2026-12-21_m1-emc-cohesion-terms", "package": str(EMC_PACKAGE), "seed": seed}
    return [finish({**p, "source": src}, f"emc2-{i:02d}") for i, p in enumerate(pairs, 1)]


# --- trimers: contacts and pick ---------------------------------------------------------------------------------------

CLASSES = ("compact", "open")  # three contacts, two contacts
TRIMERS = {"compact": 12, "open": 12}  # PROPOSAL per solvent (README §6): the author decides


def contact_matrix(mol: np.ndarray, box: np.ndarray, heavy: np.ndarray, cut: float = CONTACT_NM) -> np.ndarray:
    """N x N bool: closest heavy atoms of two molecules within the cut (minimum image per atom pair)."""
    h = mol[:, heavy]
    centre = h.mean(1)
    reach = cut + 2 * float(np.linalg.norm(h - centre[:, None], axis=-1).max())
    adj = np.zeros((len(mol),) * 2, dtype=bool)
    for i in range(len(mol) - 1):
        s = centre[i + 1 :] - centre[i]
        s -= box * np.round(s / box)
        near = i + 1 + np.nonzero(np.linalg.norm(s, axis=1) < reach)[0]
        if len(near) == 0:
            continue
        v = h[near][:, :, None] - h[i][None, None]
        v -= box * np.round(v / box)
        close = near[np.linalg.norm(v, axis=-1).min(axis=(1, 2)) < cut]
        adj[i, close] = adj[close, i] = True
    return adj


def contact_trimers(adj: np.ndarray) -> dict[str, list[tuple[int, int, int]]]:
    """Every set of three molecules joined by contacts, once, as (centre, b, c) with b < c: 'compact' (three contacts,
    centre = the lowest index) and 'open' (two contacts, centre = the molecule that has both)."""
    out: dict[str, list] = {"compact": [], "open": []}
    for m in range(len(adj)):
        nb = np.nonzero(adj[m])[0]
        for i, b in enumerate(nb):
            for c in nb[i + 1 :]:
                if not adj[b, c]:
                    out["open"].append((m, int(b), int(c)))
                elif m < b:
                    out["compact"].append((m, int(b), int(c)))
    return out


def trimer_text(elements, *mols) -> str:
    """Three fragments in Å for Psi4, in set B's format."""
    return "--\n".join("0 1\n" + "".join(f"{e} {10 * x:.6f} {10 * y:.6f} {10 * z:.6f}\n" for e, (x, y, z) in
                                         zip(elements, m)) for m in mols)  # fmt: skip


def make_trimer(mol: np.ndarray, box: np.ndarray, heavy: np.ndarray, elements: list[str], trio, kind: str) -> dict:
    """The three molecules next to each other: b and c shifted whole to the centre's image (D3's shift)."""
    a, b, c = trio
    near = {k: mol[k] - box * np.round((mol[k][0] - mol[a][0]) / box) for k in (b, c)}
    xs = [mol[a], near[b], near[c]]
    d = [
        float(np.linalg.norm(xs[i][heavy][:, None] - xs[j][heavy][None], axis=-1).min())
        for i, j in ((0, 1), (0, 2), (1, 2))
    ]
    n_contacts = sum(x < CONTACT_NM for x in d)
    if n_contacts != (3 if kind == "compact" else 2):
        raise ValueError(f"molecules {trio}: {n_contacts} contacts in the cut-out trimer, expected {kind}")
    text = trimer_text(elements, *xs)
    return {"kind": kind, "molecules": list(trio), "closest_heavy_nm": d, "elements": elements,
            "x_nm": [m.tolist() for m in xs], "xyz": text, "xyz_sha256": sb.sha256(text)}  # fmt: skip


def liquid_frames(root: Path, frames: Path, solvent: str) -> tuple[list[str], list[dict]]:
    """Elements of one molecule and the pool of frames: DMC both runs' windows, EMC D2's 33 frames."""
    pool = []
    if solvent == "emc":
        n_at, elements = d3.molecules(json.loads((root / EMC_PACKAGE / "system.json").read_text()))
        for run in EMC_RUNS:
            z = np.load(frames / f"{run}.npz")
            pool += [{"run": run, "time_ps": float(t), "box": np.diag(b), "mol": x.reshape(-1, n_at, 3).astype(float)}
                     for t, b, x in zip(z["times_ps"], z["boxes_nm"], z["positions_nm"])]  # fmt: skip
        return elements, pool
    import h5py

    doc = json.loads((root / DMC_PACKAGE / "system.json").read_text())
    n_at, elements = d3.molecules(doc)
    for run, traj in DMC_RUNS.items():
        with h5py.File(root / traj, "r") as fh:
            g = fh["particles/all"]
            for k in np.nonzero(g["position/time"][()] >= DMC_WINDOW_PS - 1e-6)[0]:
                pool.append({"run": run, "time_ps": float(g["position/time"][k]),
                             "box": np.diag(np.asarray(g["box/edges/value"][k], dtype=float)),
                             "mol": np.asarray(g["position/value"][k], dtype=float).reshape(-1, n_at, 3)})  # fmt: skip
    return elements, pool


def pick_trimers(solvent: str, elements: list[str], pool: list[dict], wanted: dict[str, int],
                 rng: np.random.Generator) -> dict:  # fmt: skip
    """One trimer per frame, from distinct random frames: all contact trimers of the wanted class in that frame are
    listed and one is drawn with equal chance. So a class mean times the number of such trimers per molecule (counted in
    every frame of the pool) is that class's share of the liquid's energy per molecule."""
    heavy = np.array([e != "H" for e in elements])
    adj = [contact_matrix(f["mol"], f["box"], heavy) for f in pool]
    lists = [contact_trimers(x) for x in adj]
    n_mol = len(pool[0]["mol"])
    counts = {k: [len(x[k]) / n_mol for x in lists] for k in CLASSES}
    kinds = [k for i in range(max(wanted.values())) for k in CLASSES if i < wanted[k]]  # alternating
    order = rng.choice(len(pool), size=len(kinds), replace=False)
    trimers = []
    for i, (kind, k) in enumerate(zip(kinds, order), 1):
        f, options = pool[int(k)], lists[int(k)][kind]
        t = make_trimer(f["mol"], f["box"], heavy, elements, options[int(rng.integers(len(options)))], kind)
        a, b, c = t["molecules"]
        trimers.append({"point": f"{solvent}3-{i:02d}", "id": f"{solvent}_{f['run']}_t{f['time_ps']:.0f}_m{a}_m{b}_m{c}",
                        "solvent": solvent, "run": f["run"], "time_ps": f["time_ps"], **t})  # fmt: skip
    per_molecule = {k: {"mean": float(np.mean(v)), "sd_over_frames": float(np.std(v, ddof=1)), "frames": len(v)}
                    for k, v in counts.items()}  # fmt: skip
    return {"solvent": solvent, "contact_nm": CONTACT_NM, "contacts_per_molecule": float(np.mean([x.sum(1) for x in adj])),
            "trimers_per_molecule": per_molecule, "trimers": trimers}  # fmt: skip


SIZING = {"compact": 16, "open": 16}  # per draw; three draws of other random streams (README §6), never used as data


def pick_sizing(root: Path, frames: Path, out: Path) -> dict:
    """Trimers that are NOT the study's, to see the scatter of the models' E3 before the sample size is proposed."""
    out.mkdir(parents=True, exist_ok=True)
    result = {}
    for k, solvent in ((2, "dmc"), (3, "emc")):
        elements, pool = liquid_frames(root, frames, solvent)
        draws = [
            pick_trimers(solvent, elements, pool, SIZING, np.random.default_rng([SEED, 10 + i, k])) for i in range(3)
        ]
        study = {t["id"] for t in json.loads((GEOMETRIES / f"trimers_{solvent}.json").read_text())["trimers"]}
        trimers = [t for d in draws for t in d["trimers"] if t["id"] not in study]
        result[f"trimers_{solvent}"] = {**draws[0], "seed": [SEED, "10-12", k], "trimers": trimers}
    for name, data in result.items():
        (out / f"{name}.json").write_text(json.dumps(data) + "\n")
    return result


def pick(root: Path, frames: Path, out: Path = GEOMETRIES) -> dict:
    """Pairs and trimers of both solvents into out/. No energy is read or computed."""
    out.mkdir(parents=True, exist_ok=True)
    result = {"pairs_dmc": pick_dmc(root), "pairs_emc": pick_emc(root, frames)}
    for k, solvent in ((2, "dmc"), (3, "emc")):
        elements, pool = liquid_frames(root, frames, solvent)
        result[f"trimers_{solvent}"] = {"seed": [SEED, k], **pick_trimers(solvent, elements, pool, TRIMERS,
                                                                          np.random.default_rng([SEED, k]))}  # fmt: skip
    for name, data in result.items():
        (out / f"{name}.json").write_text(json.dumps(data, indent=None, separators=(",", ":")) + "\n")
    return result


# --- force-field energies (oracle venv) -------------------------------------------------------------------------------


def ff_pairs(root: Path, solvent: str, pairs: list[dict]) -> list[dict]:
    """M1's pair energies by the earlier studies' code: set B's for DMC, D3's for EMC."""
    import tempfile

    with tempfile.TemporaryDirectory() as tmp:
        if solvent == "emc":
            return d3.ff(root, pairs, Path(tmp))
        doc = json.loads((root / DMC_PACKAGE / "system.json").read_text())
        return sb.ff_rows(root, doc["molecule_types"]["DMC"], doc, "DMC", pairs, Path(tmp))


SUBSETS = {"ABC": (0, 1, 2), "AB": (0, 1), "AC": (0, 2), "BC": (1, 2), "A": (0,), "B": (1,), "C": (2,)}


def three_body(e: dict[str, float]) -> float:
    return e["ABC"] - e["AB"] - e["AC"] - e["BC"] + e["A"] + e["B"] + e["C"]


def pair_sum(e: dict[str, float]) -> float:
    return e["AB"] + e["AC"] + e["BC"] - 2 * (e["A"] + e["B"] + e["C"])


def model_e3(doc: dict, species: str, trimers: list[dict]) -> list[dict]:
    """Three-body energy and pair sum of a package (kJ/mol; no box, no cutoff), Drude particles relaxed in every subset by
    tools/ffcheck/fixed_structure.py. Permanent Coulomb and LJ are sums over pairs, so only the induction can have an E3."""
    for p in ("ffcheck", "oracle"):
        sys.path.insert(0, str(REPO / "tools" / p))
    import fixed_structure as fs
    import oracle

    n_at = len(doc["molecule_types"][species]["atoms"])
    evs = {}
    for n in (1, 2, 3):
        one = {**doc, "components": [{"molecule_type": species, "count": n}], "cell_nm": None, "atom_count": n * n_at,
               "periodicity": [False] * 3}  # fmt: skip
        evs[n] = fs.Evaluator.make(oracle.topology_from_document(one, np.zeros((n * n_at, 3))))
    rows = []
    for t in trimers:
        if [a["element"] for a in doc["molecule_types"][species]["atoms"]] != t["elements"]:
            raise ValueError(f"{t['id']}: elements differ from the package's {species}")
        x = np.array(t["x_nm"])
        terms: dict[str, dict[str, float]] = {k: {} for k in ("coulomb", "lj", "induction", "total")}
        for tag, idx in SUBSETS.items():
            r = evs[len(idx)].evaluate(x[list(idx)].reshape(-1, 3))
            p = r["permanent"]
            e = {"coulomb": p["coulomb"], "lj": p["lj"] + p["lj14"], "induction": r["induction"]}
            for k, v in {**e, "total": sum(e.values())}.items():
                terms[k][tag] = v
        rows.append({"id": t["id"], "point": t["point"], "kind": t["kind"],
                     **{f"e3_{k}_kjmol": three_body(v) for k, v in terms.items()},
                     **{f"pairs_{k}_kjmol": pair_sum(v) for k, v in terms.items()}})  # fmt: skip
    return rows


def many_body_induction(doc: dict, species: str, x: np.ndarray, box: np.ndarray, u_ind_liquid: float,
                        reach_nm: tuple[float, ...] = (0.8, 1.0, 1.2, 1.4)) -> dict:  # fmt: skip
    """What a Drude model's induction in one stored frame holds beyond pairs (kJ/mol per molecule): u_ind of the liquid
    (cohesion step 0: PME, SCF) minus the sum of the pair inductions, for pairs up to several centre distances."""
    for p in ("ffcheck", "oracle"):
        sys.path.insert(0, str(REPO / "tools" / p))
    import fixed_structure as fs
    import oracle

    n_at = len(doc["molecule_types"][species]["atoms"])
    mol = x.reshape(-1, n_at, 3)
    ev = {}
    for n in (1, 2):
        one = {**doc, "components": [{"molecule_type": species, "count": n}], "cell_nm": None, "atom_count": n * n_at,
               "periodicity": [False] * 3}  # fmt: skip
        ev[n] = fs.Evaluator.make(oracle.topology_from_document(one, np.zeros((n * n_at, 3))))
    alone = np.array([ev[1].evaluate(m)["induction"] for m in mol])
    centre = mol.mean(1)
    sums = dict.fromkeys(reach_nm, 0.0)
    for i in range(len(mol) - 1):
        shift = box * np.round((centre[i + 1 :] - centre[i]) / box)
        r = np.linalg.norm(centre[i + 1 :] - shift - centre[i], axis=1)
        for j in np.nonzero(r < max(reach_nm))[0]:
            e = (
                ev[2].evaluate(np.vstack([mol[i], mol[i + 1 + j] - shift[j]]))["induction"]
                - alone[i]
                - alone[i + 1 + j]
            )
            for q in reach_nm:
                if r[j] < q:
                    sums[q] += e
    n_mol = len(mol)
    return {"u_ind_liquid": u_ind_liquid, "pair_induction": {str(q): v / n_mol for q, v in sums.items()},
            "beyond_pairs": {str(q): u_ind_liquid - v / n_mol for q, v in sums.items()}}  # fmt: skip


# --- QM three-body energies (Psi4 image) ------------------------------------------------------------------------------

LEVELS3 = {"mp2-adz": ("mp2", "aug-cc-pvdz"), "mp2-atz": ("mp2", "aug-cc-pvtz"), "mp3-adz": ("mp3", "aug-cc-pvdz")}


def qm3(trimers: list[dict], level: str, threads: int, memory: str, out: Path, limit: int = 0,
        subsets: tuple[str, ...] = tuple(SUBSETS)) -> None:  # fmt: skip
    """The seven energies of each trimer, all in the trimer's basis, by AI-1's settings (density fitting, frozen core, SCF
    to 1e-10). Saved after every energy, so a stopped job carries on; `limit` counts trimers (0: all)."""
    sys.path.insert(0, str(REPO / "tools" / "qm"))
    import ai1_ladder as lad
    import psi4

    method, basis = LEVELS3[level]
    want = ["SCF TOTAL ENERGY", "MP2 CORRELATION ENERGY"] + (["MP3 CORRELATION ENERGY"] if method == "mp3" else [])
    psi4.set_num_threads(threads)
    psi4.set_memory(memory)
    out.parent.mkdir(parents=True, exist_ok=True)
    rows = json.loads(out.read_text()) if out.exists() else []
    new = 0
    for t in trimers:
        row = next((r for r in rows if r["id"] == t["id"]), None)
        if row and set(row["energies_hartree"]) >= set(subsets):
            continue
        if limit and new >= limit:
            break
        new += 1
        if sb.sha256(t["xyz"]) != t["xyz_sha256"]:
            raise ValueError(f"{t['id']}: geometry text does not match its hash")
        if row is None:
            row = {"id": t["id"], "point": t["point"], "kind": t["kind"], "xyz_sha256": t["xyz_sha256"], "level": level,
                   "method": method, "basis": basis, "psi4": psi4.__version__, "threads": threads,
                   "energies_hartree": {}, "wall_s": {}}  # fmt: skip
            rows.append(row)
        psi4.core.set_output_file(str(out.parent / f"{out.stem}_{t['id']}.out"), True)
        mol = psi4.geometry(t["xyz"] + "units angstrom\nsymmetry c1\nno_reorient\nno_com\n")
        for tag in subsets:
            if tag in row["energies_hartree"]:
                continue
            real = [i + 1 for i in SUBSETS[tag]]
            ghost = [i for i in (1, 2, 3) if i not in real]
            lad.set_opts({"basis": basis, "scf_type": "df", "mp2_type": "df", "mp_type": "df"})
            t0 = time.time()
            e = lad.run_correlated(method, mol.extract_subsets(real, ghost) if ghost else mol, want)
            row["energies_hartree"][tag] = {k.split()[0].lower(): v for k, v in e.items()}
            row["wall_s"][tag] = round(time.time() - t0, 1)
            out.write_text(json.dumps(rows, indent=1) + "\n")
        print(f"{t['id']} {level}: done, {sum(row['wall_s'].values()):.0f} s", flush=True)  # no energy in the log


# --- three-body dispersion: ATM with Tang-Toennies damping (README §5) ------------------------------------------------

BOHR_NM = 0.0529177210903  # CODATA 2018
# Huang & Beran 2015 (10.1063/1.4927304), after von Lilienfeld & Tkatchenko 2010 (10.1063/1.3432765): van der Waals radii
# (bohr) and the damping exponent (1/bohr) as a function of their sum; read in Huang's thesis (README §5)
R_VDW = {"H": 2.63, "C": 3.34, "O": 3.07}
BETA = (-0.31, 3.43)


def tang_toennies6(x: np.ndarray) -> np.ndarray:
    return 1 - np.exp(-x) * sum(x**k / math.factorial(k) for k in range(7))


def atm(x_bohr: list[np.ndarray], elements: list[str], c6: np.ndarray, damped: bool = True) -> float:
    """Axilrod-Teller-Muto energy (hartree) over all triplets with one atom on each molecule; C9 = sqrt(C6 C6 C6)."""
    n = len(elements)
    r = np.array([R_VDW[e] for e in elements])
    beta = BETA[0] * (r[:, None] + r[None]) + BETA[1]
    blocks = {}
    for i, j in ((0, 1), (0, 2), (1, 2)):
        d = np.linalg.norm(x_bohr[i][:, None] - x_bohr[j][None], axis=-1)
        c = np.sqrt(c6[i * n : (i + 1) * n, j * n : (j + 1) * n])
        blocks[i, j] = (d, c * tang_toennies6(beta * d) if damped else c)
    (ab, fab), (ac, fac), (bc, fbc) = blocks[0, 1], blocks[0, 2], blocks[1, 2]
    ab, fab, ac, fac, bc, fbc = (ab[:, :, None], fab[:, :, None], ac[:, None], fac[:, None], bc[None], fbc[None])
    cos_a = (ab**2 + ac**2 - bc**2) / (2 * ab * ac)
    cos_b = (ab**2 + bc**2 - ac**2) / (2 * ab * bc)
    cos_c = (ac**2 + bc**2 - ab**2) / (2 * ac * bc)
    return float((fab * fac * fbc * (1 + 3 * cos_a * cos_b * cos_c) / (ab * ac * bc) ** 3).sum())


def d3_c6(x_bohr: np.ndarray, elements: list[str]) -> np.ndarray:
    """D3's C6 of every atom pair (hartree bohr^6) at this geometry, read back from s-dftd3's undamped -C6/R^6."""
    from dftd3.interface import DispersionModel, RationalDampingParam

    z = np.array([{"H": 1, "C": 6, "O": 8}[e] for e in elements])
    param = RationalDampingParam(s6=1.0, s8=0.0, a1=0.0, a2=0.0, s9=0.0)
    e = DispersionModel(z, x_bohr).get_pairwise_dispersion(param)["additive pairwise energy"]  # half per ordered pair
    return -2 * e * np.linalg.norm(x_bohr[:, None] - x_bohr[None], axis=-1) ** 6


def atm_rows(trimers: list[dict]) -> list[dict]:
    kj = d3_kj_per_hartree()
    rows = []
    for t in trimers:
        x = [np.array(m) / BOHR_NM for m in t["x_nm"]]
        c6 = d3_c6(np.vstack(x), 3 * t["elements"])
        rows.append({"id": t["id"], "point": t["point"], "kind": t["kind"], "xyz_sha256": t["xyz_sha256"],
                     "atm_tt_kjmol": atm(x, t["elements"], c6) * kj,
                     "atm_undamped_kjmol": atm(x, t["elements"], c6, damped=False) * kj})  # fmt: skip
    return rows


def d3_kj_per_hartree() -> float:
    from ai1_common import KJMOL_PER_HARTREE  # tools/qm is on the path through D3's module

    return KJMOL_PER_HARTREE


# --- reports ----------------------------------------------------------------------------------------------------------


def report_pairs(solvent: str, ff_rows: list[dict], qm_rows: list[dict], n_plan: int | None = None) -> dict:
    """README §4: D3's report on the new pairs, read only when exactly the planned pairs are in at the reading level."""
    n_plan = PLAN[solvent] if n_plan is None else n_plan
    res = d3.report(ff_rows, qm_rows)
    levels = {(str(r.get("level")).lower(), str(r.get("basis")).lower()) for r in qm_rows}
    problems = [] if res["n"] == n_plan else [f"{res['n']} of {n_plan} planned pairs"]
    if levels != {d3.READING_LEVEL}:
        problems.append(f"level {sorted(levels)}")
    t = res["total_vs_total"]
    se = t["mean_difference_kjmol"][1] / abs(t["qm_mean_kjmol"]) if res["n"] > 1 else float("nan")
    res.pop("reading_withheld", None)
    res.update(
        solvent=solvent, n_planned=n_plan, se_ratio=se, reading=None if problems else d3.reading(t["sum_ratio"], se)
    )
    if problems:
        res["reading_withheld"] = "no reading: " + "; ".join(problems)
    return res


def pooled(solvent: str, new: dict) -> dict:
    """Old 12 and new pairs together: the best estimate, never a reading (README §3)."""
    rows = old_report(solvent)["pairs"] + new["pairs"]
    m1, qm = (np.array([r[k]["total"] for r in rows]) for k in ("m1", "qm"))
    mean, se = d3.mean_se(m1 - qm)
    return {
        "n": len(rows),
        "sum_ratio": float(m1.sum() / qm.sum()),
        "se_ratio": se / abs(float(qm.mean())),
        "mean_difference_kjmol": [mean, se],
        "note": "estimate only; the reading comes from the new pairs alone",
    }


def sizing(folder: Path, options=((6, 6), (12, 12), (12, 24), (12, 36))) -> dict:
    """Mean and scatter of E3 per class in R0, R1 and ATM on the sizing trimers, the same per molecule, and the 2 SE per
    molecule that (compact, open) trimers would give if QM scattered like R0 (the larger of the two models) plus ATM."""
    out = {}
    for solvent in ("dmc", "emc"):
        per_mol = json.loads((folder / f"trimers_{solvent}.json").read_text())["trimers_per_molecule"]
        model = json.loads((folder / f"model_e3_{solvent}.json").read_text())
        at = json.loads((folder / f"atm_{solvent}.json").read_text())
        e3 = {m: {r["id"]: (r["kind"], r["e3_total_kjmol"]) for r in model[m]} for m in ("r0", "r1")}
        e3["atm"] = {r["id"]: (r["kind"], r["atm_tt_kjmol"]) for r in at}
        e3["r0+atm"] = {i: (k, v + e3["atm"][i][1]) for i, (k, v) in e3["r0"].items()}
        res = {}
        for m, rows in e3.items():
            v = {c: np.array([x for k, x in rows.values() if k == c]) for c in CLASSES}
            res[m] = {**{c: {"n": len(y), "mean": float(y.mean()), "sd": float(y.std(ddof=1))} for c, y in v.items()},
                      "per_molecule": list(stratified(v, per_mol))}  # fmt: skip
        sd = {c: per_mol[c]["mean"] * res["r0+atm"][c]["sd"] for c in CLASSES}
        res["two_se_per_molecule"] = {f"{c}+{o}": 2 * math.hypot(sd["compact"] / math.sqrt(c), sd["open"] / math.sqrt(o))
                                      for c, o in options}  # fmt: skip
        out[solvent] = {"trimers_per_molecule": per_mol, **res}
    return out


# M1's heat of vaporization minus the target (kJ/mol): studies/2026-12-23_cohesion-step0/README.md, "Systems"
EXCESS = {"emc": 54.56 - 40.35, "dmc": 50.23 - 38.02}
LEVEL_FLOOR = 0.81  # kJ/mol per molecule: the largest error of MP2+ATM(TT) against CCSD(T) in Nelson & Sherrill 2024


def stratified(values: dict[str, np.ndarray], per_molecule: dict) -> tuple[float, float]:
    """Sum over the classes of (trimers per molecule) x (class mean), and its SE."""
    mean = sum(per_molecule[k]["mean"] * v.mean() for k, v in values.items())
    var = sum(per_molecule[k]["mean"] ** 2 * v.var(ddof=1) / len(v) for k, v in values.items())
    return float(mean), math.sqrt(var)


def trimer_reading(e3: float, se: float, excess: float) -> str:
    """README §7, PROPOSAL: e3 (contact trimers, per molecule) against half of M1's excess, with 2 SE and the level's floor."""
    margin = 2 * se + LEVEL_FLOOR
    if e3 - margin >= excess / 2:
        return "the three-body term carries at least half of the excess"
    if e3 + margin <= excess / 2:
        return "the three-body term carries less than half of the excess"
    return "not decided"


def report_trimers(picked: dict, qm_rows: list[dict], atm_rows_: list[dict], models: dict[str, list[dict]]) -> dict:
    """Per trimer and per molecule: E3 of QM (MP2 part, ATM part, sum) and of the models; readings of README §7."""
    kj = d3_kj_per_hartree()
    qm = {r["id"]: r for r in qm_rows}
    at = {r["id"]: r["atm_tt_kjmol"] for r in atm_rows_}
    by_model = {m: {r["id"]: r["e3_total_kjmol"] for r in rows} for m, rows in models.items()}
    rows = []
    for t in picked["trimers"]:
        e = qm.get(t["id"], {}).get("energies_hartree", {})
        if set(e) != set(SUBSETS) or t["id"] not in at:
            continue
        parts = {k: three_body({s: e[s][k] for s in SUBSETS}) * kj for k in ("scf", "mp2")}
        rows.append({"id": t["id"], "kind": t["kind"], "hf": parts["scf"], "mp2": parts["scf"] + parts["mp2"],
                     "atm": at[t["id"]], "qm": parts["scf"] + parts["mp2"] + at[t["id"]],
                     **{m: v[t["id"]] for m, v in by_model.items()}})  # fmt: skip
        if "mp3" in e["ABC"]:  # the check of README §5: MP2.5 has a three-body dispersion of its own
            rows[-1]["mp2p5"] = parts["scf"] + (parts["mp2"] + three_body({s: e[s]["mp3"] for s in SUBSETS}) * kj) / 2
    per_mol = picked["trimers_per_molecule"]
    out = {
        "solvent": picked["solvent"],
        "n": len(rows),
        "levels": sorted({r["level"] for r in qm_rows}),
        "trimers": rows,
    }
    if any(sum(r["kind"] == k for r in rows) < 2 for k in CLASSES):
        return {**out, "reading": None, "reading_withheld": "fewer than two trimers of a class"}

    def per_molecule(f) -> list[float]:
        return list(stratified({k: np.array([f(r) for r in rows if r["kind"] == k]) for k in CLASSES}, per_mol))

    out["per_molecule_kjmol"] = {c: per_molecule(lambda r, c=c: r[c]) for c in ("hf", "mp2", "atm", "qm", *by_model)}
    excess = EXCESS[picked["solvent"]]
    out["excess_kjmol"], out["share_of_excess"] = excess, out["per_molecule_kjmol"]["qm"][0] / excess
    out["model_minus_mp2_kjmol"] = {}
    # a Drude model has induction only, so it is judged against MP2 without ATM
    for m in sorted(set(by_model) - {"m1"}):
        d, se = per_molecule(lambda r, m=m: r[m] - r["mp2"])
        out["model_minus_mp2_kjmol"][m] = {
            "difference": d,
            "se": se,
            "reading": "agrees" if abs(d) <= max(2 * se, LEVEL_FLOOR) else "differs",
        }
    missing = len(picked["trimers"]) - len(rows)
    out["reading"] = None if missing else trimer_reading(*out["per_molecule_kjmol"]["qm"], excess)
    if missing:
        out["reading_withheld"] = f"{len(rows)} of {len(picked['trimers'])} trimers"
        for v in out["model_minus_mp2_kjmol"].values():
            v["reading"] = None
    return out


# --- main -------------------------------------------------------------------------------------------------------------


def dump(path: Path, data) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(data, indent=1, ensure_ascii=False) + "\n")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    sub.add_parser("design")
    p = sub.add_parser("pick")
    p.add_argument("--root", type=Path, required=True, help="the checkout that holds the runs")
    p.add_argument("--frames", type=Path, required=True, help="D2's frames (emc_s1a.npz ...)")
    p.add_argument("--sizing", type=Path, help="write the sizing trimers here instead of the study's pick")
    for name in ("ff", "model-e3"):
        s = sub.add_parser(name)
        s.add_argument("--root", type=Path, required=True)
        s.add_argument("--out", type=Path, required=True, help="output folder")
        if name == "model-e3":
            s.add_argument("--models", type=Path, required=True, help="cohesion step 0's packages (README §8)")
            s.add_argument("--geometries", type=Path, default=GEOMETRIES, help="folder with trimers_<solvent>.json")
    for name in ("qm3", "atm"):
        s = sub.add_parser(name)
        s.add_argument("--trimers", type=Path, required=True)
        s.add_argument("--out", type=Path, required=True)
        if name == "qm3":
            s.add_argument("--level", choices=LEVELS3, default="mp2-adz")
            s.add_argument("--limit", type=int, default=0, help="at most this many trimers (0: all)")
            s.add_argument("--threads", type=int, default=12)
            s.add_argument("--memory", default="16 GB")
    z = sub.add_parser("sizing", help="scatter of E3 in the models and ATM on the sizing trimers")
    z.add_argument("folder", type=Path)
    b = sub.add_parser("many-body", help="a Drude model's induction beyond pairs in one frame of cohesion step 0")
    b.add_argument("--frames", type=Path, required=True, help="step 0's local/frames/<run>.npz")
    b.add_argument("--terms", type=Path, required=True, help="step 0's local/terms/<run>_<model>.json")
    b.add_argument("--model", type=Path, required=True, help="the package")
    b.add_argument("--index", type=int, default=0, help="frame")
    r = sub.add_parser("report-pairs")
    r.add_argument("--ff", type=Path, required=True)
    t = sub.add_parser("report-trimers")
    t.add_argument("--atm", type=Path, required=True)
    t.add_argument("--model", type=Path, required=True, help="the output of model-e3 for this solvent")
    for s in (r, t):
        s.add_argument("--solvent", choices=("dmc", "emc"), required=True)
        s.add_argument("--qm", type=Path, required=True)
        s.add_argument("--out", type=Path, required=True)
    a = ap.parse_args()

    if a.cmd == "design":
        print(json.dumps([design(s) for s in ("dmc", "emc")], indent=1))
    elif a.cmd == "pick":
        for name, data in (pick_sizing(a.root, a.frames, a.sizing) if a.sizing else pick(a.root, a.frames)).items():
            items = data["trimers"] if isinstance(data, dict) else data
            print(name, len(items), data.get("trimers_per_molecule", "") if isinstance(data, dict) else "")
    elif a.cmd == "ff":
        for solvent in ("dmc", "emc"):
            pairs = json.loads((GEOMETRIES / f"pairs_{solvent}.json").read_text())
            dump(a.out / f"ff_{solvent}.json", ff_pairs(a.root, solvent, pairs))
    elif a.cmd == "model-e3":
        for solvent, m1 in (("dmc", a.root / DMC_PACKAGE), ("emc", a.root / EMC_PACKAGE)):
            trimers = json.loads((a.geometries / f"trimers_{solvent}.json").read_text())["trimers"]
            paths = {"m1": m1, **{m: a.models / f"{solvent}_{m}.ucsys" for m in ("r0", "r1")}}
            docs = {m: json.loads((q / "system.json").read_text()) for m, q in paths.items()}
            dump(
                a.out / f"model_e3_{solvent}.json",
                {m: model_e3(doc, solvent.upper(), trimers) for m, doc in docs.items()},
            )
    elif a.cmd == "qm3":
        qm3(json.loads(a.trimers.read_text())["trimers"], a.level, a.threads, a.memory, a.out, a.limit)
    elif a.cmd == "atm":
        dump(a.out, atm_rows(json.loads(a.trimers.read_text())["trimers"]))
    elif a.cmd == "sizing":
        print(json.dumps(sizing(a.folder), indent=1))
    elif a.cmd == "many-body":
        doc = json.loads((a.model / "system.json").read_text())
        z = np.load(a.frames)
        row = json.loads(a.terms.read_text())["frames"][a.index]
        species, k = doc["components"][0]["molecule_type"], row["frame"]
        x, box = z["positions_nm"][k].astype(float), np.diag(z["boxes_nm"][k]).astype(float)
        n_mol = len(x) // len(doc["molecule_types"][species]["atoms"])
        print(json.dumps(many_body_induction(doc, species, x, box, row["induction"] / n_mol), indent=1))
    elif a.cmd == "report-pairs":
        planned = {p["id"] for p in json.loads((GEOMETRIES / f"pairs_{a.solvent}.json").read_text())[: PLAN[a.solvent]]}
        ff_rows = [x for x in json.loads(a.ff.read_text()) if x["id"] in planned]
        qm_rows = [x for x in json.loads(a.qm.read_text()) if x["id"] in planned]
        res = report_pairs(a.solvent, ff_rows, qm_rows)
        res["pooled_with_old"] = pooled(a.solvent, res)
        dump(a.out, res)
        print(json.dumps({k: v for k, v in res.items() if k != "pairs"}, indent=1))
    else:
        picked = json.loads((GEOMETRIES / f"trimers_{a.solvent}.json").read_text())
        res = report_trimers(picked, *(json.loads(x.read_text()) for x in (a.qm, a.atm, a.model)))
        dump(a.out, res)
        print(json.dumps({k: v for k, v in res.items() if k != "trimers"}, indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
