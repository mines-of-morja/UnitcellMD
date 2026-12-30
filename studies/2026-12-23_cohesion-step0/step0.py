"""Cohesion step 0 (README.md): at M1's Lennard-Jones, can any charge set give the measured ΔH_vap of EMC and DMC?

Three steps, three environments (the oracle venv has OpenMM but not h5py; the analysis venv the reverse). `run.sh`
runs them in order, after writing the scratch R1 parameters and building the variant packages:

    ucmd-analysis/.venv/bin/python step0.py extract --data DATA_ROOT     # stored frames -> local/frames/*.npz
    tools/oracle/.venv/bin/python   step0.py compute --data DATA_ROOT     # energies -> local/terms/*.json
    ucmd-analysis/.venv/bin/python step0.py report                        # rules 0a, 0b -> local/result.json

DATA_ROOT holds the run data (the main checkout); run.toml paths in config.toml are relative to it. Every step skips
what is already complete, so a stopped job can simply run again. `compute --frames 0` (a smoke test) writes to another
folder and never counts as complete: the report withholds every verdict until all frames of all models are in.

Energies: tools/ffcheck/fixed_structure.py (D2's split, with the Drude particles relaxed by SCF). Units: kJ/mol, nm.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import sys
import tomllib
from pathlib import Path

import numpy as np

STUDY = Path(__file__).resolve().parent
REPO = STUDY.parents[1]
LOCAL = STUDY / "local"
M1_CHARGE_SCALE = 1.14  # LigParGen's 1.14*CM1A-LBCC (package provenance; ADR 0009); B1 divides it out
OWN = ("m0", "m1")  # the run's own package
BONDED_KEYS = ("bonds", "angles", "dihedrals", "impropers")
BONDED_TERMS = ("bond", "angle", "dihedral", "improper")  # fixed_structure.py term names


def load_config(path: Path = STUDY / "config.toml") -> dict:
    return tomllib.loads(path.read_text(encoding="utf-8"))


def frame_times(spec: dict) -> np.ndarray:
    """The wanted frame times (ps), start to stop inclusive."""
    n = round((spec["stop"] - spec["start"]) / spec["step"])
    return spec["start"] + spec["step"] * np.arange(n + 1)


def select_frames(stored_ps: np.ndarray, wanted_ps: np.ndarray, tol_ps: float = 1e-3) -> list[int]:
    """Indices of the stored frames at the wanted times; a wanted time that is not stored is an error."""
    idx = []
    for t in wanted_ps:
        i = int(np.argmin(np.abs(stored_ps - t)))
        if abs(stored_ps[i] - t) > tol_ps:
            raise ValueError(f"no stored frame at {t} ps (nearest {stored_ps[i]} ps)")
        idx.append(i)
    return idx


def run_settings(data: Path, run_toml: str) -> dict:
    """What the run used: its package, trajectory, cutoff, Ewald tolerance and LJ tail (from its run.toml)."""
    path = data / run_toml
    rt = tomllib.loads(path.read_text(encoding="utf-8"))
    (ff,) = [p for p in rt["providers"] if p["kind"] == "force-field"]
    if ff.get("coulomb") != "pme":
        raise ValueError(f"{run_toml}: coulomb {ff.get('coulomb')!r}, step 0 expects PME")
    out = path.parent / rt["output"]["directory"]
    return {
        "run_toml": path,
        "package": path.parent / rt["system"],
        "trajectory": out / rt["output"]["trajectory"]["file"],
        "cutoff_nm": float(ff["cutoff_nm"]),
        "ewald_tolerance": float(ff["ewald_tolerance"]),
        "tail": bool(ff.get("dispersion_correction", False)),
    }


def jobs(cfg: dict, species: list[str] | None = None, models: list[str] | None = None,
         runs: list[str] | None = None):  # fmt: skip
    """(species, its config, run, model) for every energy evaluation of the step (optionally only some)."""
    for sp, c in cfg["species"].items():
        if species and sp not in species:
            continue
        for run in c["runs"]:
            if runs and run["label"] not in runs:
                continue
            for model in c["models"]:
                if models and model not in models:
                    continue
                yield sp, c, run, model


# --- step 1: frames (analysis venv) ------------------------------------------------------------------------------


def extract(cfg: dict, data: Path, out: Path) -> None:
    import h5py

    out.mkdir(parents=True, exist_ok=True)
    for sp, c in cfg["species"].items():
        wanted = frame_times(c["times_ps"])
        for run in c["runs"]:
            dst = out / f"{run['label']}.npz"
            if dst.exists():
                print(f"{run['label']}: frames exist")
                continue
            rs = run_settings(data, run["run_toml"])
            with h5py.File(rs["trajectory"], "r") as fh:
                t = fh["particles/all/position/time"][()]
                idx = select_frames(t, wanted)
                pos = np.asarray(fh["particles/all/position/value"][idx], dtype=np.float64)
                box = np.asarray(fh["particles/all/box/edges/value"][idx], dtype=np.float64)
            tmp = dst.with_name(dst.stem + ".part.npz")
            np.savez(tmp, times_ps=t[idx], positions_nm=pos, boxes_nm=box)
            os.replace(tmp, dst)
            print(f"{sp} {run['label']}: {len(idx)} frames, {t[idx][0]:.0f}..{t[idx][-1]:.0f} ps")


# --- step 2: energies (oracle venv) ------------------------------------------------------------------------------


def _only_type(doc: dict) -> tuple[str, dict]:
    (item,) = doc["molecule_types"].items()
    return item


def compare_to_reference(model: str, doc: dict, ref: dict) -> dict:
    """What a variant changes against the frames' package (M1): it must keep M1's LJ per atom and every bonded term,
    because step 0 asks what the charges can do at M1's LJ. B1 must be M1's charges / 1.14; B2 has no Drude particles
    and no K_LJ. Returns the differences for the record; raises if a definition is broken."""
    (_, mt), (_, mr) = _only_type(doc), _only_type(ref)
    ta, tr = doc["forcefield"]["atom_types"], ref["forcefield"]["atom_types"]
    lj = all(
        (ta[a["type"]]["sigma_nm"], ta[a["type"]]["epsilon_kjmol"]) == (tr[b["type"]]["sigma_nm"], tr[b["type"]]["epsilon_kjmol"])
        for a, b in zip(mt["atoms"], mr["atoms"], strict=True)
    )  # fmt: skip
    bonded = all(mt.get(k) == mr.get(k) for k in BONDED_KEYS)
    rule = (doc["forcefield"]["combination_rule"], doc["forcefield"]["scale_14_lj"], doc["forcefield"]["scale_14_coulomb"])
    rule_ref = (ref["forcefield"]["combination_rule"], ref["forcefield"]["scale_14_lj"], ref["forcefield"]["scale_14_coulomb"])  # fmt: skip
    q = np.array([a["charge_e"] for a in mt["atoms"]])
    qr = np.array([a["charge_e"] for a in mr["atoms"]])
    scale = doc["forcefield"].get("lj_species_scale") or []
    n_drude = sum("drude" in a for a in mt["atoms"])
    rec = {"lj_per_atom_as_m1": lj, "bonded_as_m1": bonded, "rules_as_m1": rule == rule_ref,
           "charge_max_abs_diff_e": float(np.max(np.abs(q - qr))), "net_charge_e": float(q.sum()),
           "drude_particles": n_drude, "k_lj": [s["epsilon_scale"] for s in scale]}  # fmt: skip
    problems = [k for k in ("lj_per_atom_as_m1", "bonded_as_m1", "rules_as_m1") if not rec[k]]
    if model == "b1" and not np.allclose(q * M1_CHARGE_SCALE, qr, rtol=0.0, atol=1e-9):
        problems.append("b1 charges are not M1's / 1.14")
    if model in ("b1", "b2") and (n_drude or scale):
        problems.append(f"{model} has Drude particles or a K_LJ")
    if problems:
        raise ValueError(f"variant {model}: {', '.join(problems)}")
    return rec


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def compute(cfg: dict, data: Path, frames_dir: Path, packages: Path, out: Path, *, species=None, models=None,
            runs=None, select: list[int] | None = None) -> None:  # fmt: skip
    sys.path.insert(0, str(REPO / "tools" / "ffcheck"))
    import fixed_structure as fs

    out.mkdir(parents=True, exist_ok=True)
    for sp, c, run, model in jobs(cfg, species, models, runs):
        dst = out / f"{run['label']}_{model}.json"
        if dst.exists() and select is None:
            print(f"{dst.name}: exists")
            continue
        rs = run_settings(data, run["run_toml"])
        ref = fs.read_document(rs["package"])
        if model in OWN:
            pkg, doc, composition, diff = rs["package"], ref, None, None
        else:
            pkg = packages / f"{sp.lower()}_{model}.ucsys"
            doc = fs.read_document(pkg)
            composition = ref
            diff = compare_to_reference(model, doc, ref)
        frames = dict(np.load(frames_dir / f"{run['label']}.npz"))
        print(f"{sp} {run['label']} {model}: {pkg.name}, cutoff {rs['cutoff_nm']} nm, box {c['box']}", flush=True)
        res = fs.liquid_terms(doc, frames, reference_doc=composition, cutoff_nm=rs["cutoff_nm"],
                              ewald_tolerance=rs["ewald_tolerance"], tail=rs["tail"], select=select,
                              scf_platform=cfg["numerics"]["scf_platform"], box=c["box"],
                              log=lambda s: print("  " + s, flush=True))  # fmt: skip
        res.update({"species": sp, "run": run["label"], "model": model, "select": select,
                    "package": pkg.name, "package_sha256": _sha256(pkg / "system.json"),
                    "frames_package_sha256": _sha256(rs["package"] / "system.json"),
                    "run_toml": run["run_toml"], "variant_against_m1": diff})  # fmt: skip
        tmp = dst.with_name(dst.name + ".part")
        tmp.write_text(json.dumps(fs._jsonable(res), indent=1) + "\n", encoding="utf-8")
        os.replace(tmp, dst)
        print(f"  per molecule: {json.dumps(res['per_molecule_kJ_mol'])}", flush=True)


# --- step 3: report (analysis venv) ------------------------------------------------------------------------------


def target(targets: dict, system: str) -> dict:
    """The primary T7 enthalpy-of-vaporization row of `system` in targets.json."""
    (row,) = [r for r in targets["rows"] if r["target"] == "T7" and r["quantity"] == "enthalpy of vaporization"
              and r["system"] == system and r["primary"]]  # fmt: skip
    return {k: row[k] for k in ("value", "uncertainty", "kind", "T_C", "ledger_id")}


def model_means(results: list[dict]) -> dict:
    """Per-molecule frame means over all runs of one model (kJ/mol), with an error: the SE over runs (D2's) for
    several runs, half the difference of the two halves of the frames for one run (the DMC calibration's)."""
    keys = ("coulomb", "lj", "induction", "alone")
    per_run = []
    for res in results:
        n = res["n_molecules"]
        f = res["frames"]
        per_run.append({
            "coulomb": np.array([r["coulomb"] for r in f]) / n,
            "lj": np.array([r["lj"] + r["lj14"] + r["lj_tail"] for r in f]) / n,
            "induction": np.array([r["induction"] for r in f]) / n,
            "alone": np.array([r["alone_total_sum"] for r in f]) / n,
        })  # fmt: skip
    for d in per_run:
        d["inter"] = d["coulomb"] + d["lj"] + d["induction"]
    out = {}
    for k in (*keys, "inter"):
        means = [float(d[k].mean()) for d in per_run]
        if len(per_run) > 1:
            err, kind = float(np.std(means, ddof=1) / math.sqrt(len(means))), "SE over runs"
        else:
            a = per_run[0][k]
            h = len(a) // 2
            kind = "half the difference of the halves"
            err = float(abs(a[:h].mean() - a[h:].mean()) / 2) if h else None  # one frame: no error
        out[k] = (float(np.mean(means)), err)
    out["error_kind"] = kind
    out["n_frames"] = sum(len(d["coulomb"]) for d in per_run)
    out["bonded_max_abs"] = max(abs(r[t]) for res in results for r in res["frames"] for t in BONDED_TERMS)
    return out


def u_gas(cfg_species: dict) -> tuple[float, float]:
    g = cfg_species["u_gas"]
    if "value" in g:
        return float(g["value"]), float(g["se"])
    d = json.loads((REPO / g["file"]).read_text(encoding="utf-8"))
    return float(d[g["mean"]]), float(d[g["se"]])


def verdict_0a(bound: float, target_value: float, band: float) -> str:
    """Proposal B §3 row 0a (DMC): yes if the LJ-only bound ≥ target − band."""
    return "yes" if bound >= target_value - band else "no"


def verdict_0b(dh_fixed: float, target_value: float, band: float, allowance: float) -> str:
    """Proposal B §3 row 0b: in if ΔH_vap at fixed structure lies within band + allowance of experiment."""
    return "in" if abs(dh_fixed - target_value) <= band + allowance else "out"


def report(cfg: dict, terms: dict[tuple[str, str], list[dict]], gas_constant: float) -> dict:
    """Rules 0a and 0b from the energies. `terms[(species, model)]` lists the outputs of every run of that model.
    Verdicts are None unless every run of every model of the species is complete (all frames)."""
    tg = json.loads((REPO / cfg["rules"]["targets"]).read_text(encoding="utf-8"))
    band = float(tg["bands"]["T7"]["dh_vap_absolute_kJ_mol"])
    allowance = float(cfg["rules"]["relaxation_allowance_kJ_mol"])
    out = {"band_T7_kJ_mol": band,
           "relaxation_allowance_kJ_mol": {"value": allowance, "status": "proposed, pending the author"},
           "species": {}}  # fmt: skip
    for sp, c in cfg["species"].items():
        rt = gas_constant * c["T_K"]
        tv = target(tg, c["target"])
        complete = all(
            len(terms.get((sp, m), [])) == len(c["runs"]) and all(r["select"] is None for r in terms[(sp, m)])
            for m in c["models"]
        )  # fmt: skip
        s = {"RT_kJ_mol": rt, "target": tv, "complete": complete, "models": {}}
        for m in c["models"]:
            if not terms.get((sp, m)):
                continue
            mm = model_means(terms[(sp, m)])
            rec = {k: mm[k] for k in ("coulomb", "lj", "induction", "inter", "alone")}
            rec.update(error_kind=mm["error_kind"], n_frames=mm["n_frames"], bonded_max_abs=mm["bonded_max_abs"],
                       bonded_cancel=mm["bonded_max_abs"] <= cfg["rules"]["bonded_cancel_kJ_mol"])  # fmt: skip
            rec["dh_vap_fixed_structure"] = -mm["inter"][0] + rt
            s["models"][m] = rec
        own = next((m for m in c["models"] if m in OWN), None)
        if own in s["models"]:
            r = s["models"][own]
            ug = u_gas(c)
            relax = r["alone"][0] - ug[0]
            bound = -r["lj"][0] + rt - relax
            s["step_0a"] = {
                "model": own, "u_gas": ug, "relaxation": relax,
                "lj_only_bound": bound, "coulomb_share": r["coulomb"][0] / (r["coulomb"][0] + r["lj"][0]),
                "dh_vap_from_frames": r["dh_vap_fixed_structure"] - relax, "dh_vap_md": c["dhvap_md_kJ_mol"],
                "bound_minus_target": bound - tv["value"],
            }  # fmt: skip
            if sp == "DMC":
                s["step_0a"]["rule"] = "B §3 row 0a: yes if bound >= target - band"
                s["step_0a"]["verdict"] = verdict_0a(bound, tv["value"], band) if complete else None
            elif sp == "EMC":
                s["step_0a"]["rule"] = "none pre-registered (B gives the number for DMC only); for the author"
            if "d2_per_molecule_kJ_mol" in c:
                d2 = c["d2_per_molecule_kJ_mol"]
                s["step_0a"]["d2_reproduced"] = all(abs(r[k][0] - d2[k]) <= 0.005 + 1e-9 for k in d2)
        if len(c["models"]) > 1:
            relax = s.get("step_0a", {}).get("relaxation")
            s["step_0b"] = {}
            for m, r in s["models"].items():
                if m in OWN:
                    continue
                dh = r["dh_vap_fixed_structure"]
                s["step_0b"][m] = {
                    "dh_vap_fixed_structure": dh, "minus_target": dh - tv["value"],
                    "minus_m1_relaxation": None if relax is None else dh - relax,
                    "verdict": verdict_0b(dh, tv["value"], band, allowance) if complete else None,
                }  # fmt: skip
        out["species"][sp] = s
    return out


def read_terms(folder: Path) -> dict[tuple[str, str], list[dict]]:
    terms: dict[tuple[str, str], list[dict]] = {}
    for p in sorted(folder.glob("*.json")):
        res = json.loads(p.read_text(encoding="utf-8"))
        terms.setdefault((res["species"], res["model"]), []).append(res)
    return terms


def print_report(res: dict) -> None:
    print(f"T7 band {res['band_T7_kJ_mol']} kJ/mol; relaxation allowance {res['relaxation_allowance_kJ_mol']}")
    for sp, s in res["species"].items():
        state = "complete" if s["complete"] else "INCOMPLETE: no verdicts (smoke or partial)"
        print(f"\n{sp}: target {s['target']['value']} kJ/mol ({s['target']['kind']}), RT {s['RT_kJ_mol']:.3f}; {state}")
        print("  model   u_Coul        u_LJ          u_ind         dH_vap(fixed)  frames")
        for m, r in s["models"].items():
            cells = " ".join(f"{r[k][0]:8.3f}±{r[k][1]:.3f}" if r[k][1] is not None else f"{r[k][0]:8.3f}±  -  "
                             for k in ("coulomb", "lj", "induction"))  # fmt: skip
            print(f"  {m:5s} {cells} {r['dh_vap_fixed_structure']:9.3f} {r['n_frames']:6d}  "
                  f"bonded cancel {r['bonded_cancel']}")  # fmt: skip
        if "step_0a" in s:
            a = s["step_0a"]
            print(f"  0a: relaxation {a['relaxation']:.3f}, LJ-only bound {a['lj_only_bound']:.3f} "
                  f"(target {s['target']['value']}), verdict {a.get('verdict', '-')}; dH_vap from the frames "
                  f"{a['dh_vap_from_frames']:.3f} against MD {a['dh_vap_md']}")  # fmt: skip
        for m, b in s.get("step_0b", {}).items():
            print(f"  0b {m}: dH_vap(fixed) {b['dh_vap_fixed_structure']:.3f}, minus target {b['minus_target']:+.3f}, "
                  f"verdict {b['verdict']}")  # fmt: skip


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    e = sub.add_parser("extract")
    e.add_argument("--data", type=Path, default=REPO)
    e.add_argument("--out", type=Path, default=LOCAL / "frames")
    cp = sub.add_parser("compute")
    cp.add_argument("--data", type=Path, default=REPO)
    cp.add_argument("--frames-dir", type=Path, default=LOCAL / "frames")
    cp.add_argument("--packages", type=Path, default=LOCAL / "packages")
    cp.add_argument("--out", type=Path, default=None, help="default: local/terms, or local/smoke with --frames")
    cp.add_argument("--species", nargs="*")
    cp.add_argument("--models", nargs="*")
    cp.add_argument("--runs", nargs="*", help="run labels (config.toml)")
    cp.add_argument("--frames", dest="select", help="comma-separated frame indices (a smoke test; never complete)")
    r = sub.add_parser("report")
    r.add_argument("--terms", type=Path, default=LOCAL / "terms")
    r.add_argument("--out", type=Path, default=None, help="default: local/result.json (local/result_smoke.json)")
    a = ap.parse_args(argv)
    cfg = load_config()
    if a.cmd == "extract":
        extract(cfg, a.data, a.out)
    elif a.cmd == "compute":
        select = None if a.select is None else [int(s) for s in a.select.split(",")]
        out = a.out or (LOCAL / ("terms" if select is None else "smoke"))
        compute(cfg, a.data, a.frames_dir, a.packages, out, species=a.species, models=a.models, runs=a.runs,
                select=select)
    else:
        from ucmd_analysis import constants

        res = report(cfg, read_terms(a.terms), constants.GAS_CONSTANT_KJ_PER_MOL_K)
        name = "result.json" if a.terms.name == "terms" else f"result_{a.terms.name}.json"
        (a.out or a.terms.parent / name).write_text(json.dumps(res, indent=1) + "\n", encoding="utf-8")
        print_report(res)
    return 0


if __name__ == "__main__":
    sys.exit(main())
