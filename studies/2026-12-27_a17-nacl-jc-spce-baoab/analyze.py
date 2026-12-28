"""Analysis of A1.7 target 2 (README.md; criterion §6 and extension rule §5.3 are fixed there; planned, not approved).

    HDF5_USE_FILE_LOCKING=FALSE ../../ucmd-analysis/.venv/bin/python -I analyze.py verdict
        Γ of every finished production run, the verdict of README §6 and the reported items of §7
        -> result/result.json
    HDF5_USE_FILE_LOCKING=FALSE ../../ucmd-analysis/.venv/bin/python -I analyze.py extension SYSTEM
        the extension rule of README §5.3 for one run; it keeps only the standard error, never the value
        -> result/extension_SYSTEM.json; prints "extend" or "complete…"

Γ = TDF_molal of ucmd-analysis `thermodynamic_factor` (ions as one species, water the solvent), form `matrix`,
k ≤ 4 nm⁻¹, frames after 2 ns, every second frame (10 ps), 10 blocks: the criterion of 2026-11-27, plus the
precision condition of design A1.7 §9.5 item 2.
"""

from __future__ import annotations

import json
import math
import subprocess
import sys
import tomllib
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import rigid

T0_K = 298.15
SKIP_PS = 2000.0
STRIDE = 2  # every second frame (10 ps); the slowest mode relaxes in about 0.4-0.6 ns (design §9.3)
N_BLOCKS = 10
K_MAX = 4.0  # nm⁻¹, the criterion's fit range
PRIMARY = f"matrix_k{K_MAX:g}"
SCAN = ((3.0, "matrix"), (5.0, "matrix"), (4.0, "coulomb"), (4.0, "scalar"))  # reported only (§7)
JUDGED = {"nacl_m1_w4000": "1", "nacl_m2_w4000": "2", "nacl_m3_w4000": "3"}
PRECISION = ("nacl_m2_w4000", "nacl_m3_w4000")  # SE <= sigma_ref required (design §9.5 item 2)
SIZE_CHECK = ("nacl_m3_w2000", "nacl_m3_w4000")
MOLALITY = {"nacl_m1_w4000": 1.0, "nacl_m2_w4000": 2.0, "nacl_m3_w4000": 3.0, "nacl_m3_w2000": 3.0}
MAX_NS = 102.0  # extension cap (design §9.4)
SEGMENT_NS = 20.0


def reference() -> dict:
    return json.loads((HERE / "reference.json").read_text())["gamma"]


def ledger_table_iv() -> dict:
    ledger = json.loads((HERE.parents[1] / "docs/research/summary/literature.json").read_text())
    return ledger["entries"]["mester2015_jc_spce_lngamma"]["value"]["table_IV"]


# -- the fixed rules ------------------------------------------------------------------------------------------------


def verdict(value: float, se: float, ref: float, ref_err: float, precision_required: bool) -> dict:
    """README §6: outside |Γ - Γ_ref| <= 2 sqrt(SE² + σ_ref²) FAIL; inside it "not resolved" where the precision
    condition applies and SE > σ_ref, else pass."""
    bound = 2.0 * math.hypot(se, ref_err)
    diff = value - ref
    out = {"value": value, "se": se, "reference": ref, "reference_err": ref_err, "difference": diff, "bound": bound,
           "precision_required": precision_required}  # fmt: skip
    if abs(diff) > bound:
        return {**out, "verdict": "FAIL"}
    if precision_required and se > ref_err:
        return {**out, "verdict": "not resolved"}
    return {**out, "verdict": "pass"}


def overall(step0_passed: bool | None, verdicts: dict[str, str]) -> str:
    """README §6 item 3: pass only if Step 0 passed and all three judged systems pass."""
    judged = [verdicts.get(name) for name in JUDGED]
    if "FAIL" in judged:
        return "FAIL"
    if step0_passed is not True or any(v is None or v.startswith("not judged") for v in judged):
        return "incomplete"
    if any(v.startswith("not resolved") for v in judged):
        return "not resolved"
    return "pass"


def extension_decision(system: str, se: float | None, refused: bool, length_ns: float) -> str:
    """README §5.3, reading only the SE: a judged system whose blocks were refused as too short is continued
    (criterion of 2026-11-27); at 2 and 3 mol/kg one whose SE exceeds σ_ref too; 20 ns at a time, up to 102 ns."""
    if system not in JUDGED:
        return "complete"
    sigma = reference()[JUDGED[system]]["uncertainty"]
    wants = refused or (system in PRECISION and se is not None and se > sigma)
    if not wants:
        return "complete"
    return "extend" if length_ns + SEGMENT_NS <= MAX_NS + 1e-9 else "complete: cap of 102 ns reached"


def trapezoid_ln_gamma(gammas: dict[float, tuple[float, float]]) -> tuple[float, float]:
    """ln γ(3) - ln γ(1) = ∫ (Γ - 1) d ln m, trapezoid over m = 1, 2, 3; error from independent SEs (§7)."""
    m = sorted(gammas)
    x = np.log(m)
    w = np.zeros(len(m))
    w[:-1] += 0.5 * np.diff(x)
    w[1:] += 0.5 * np.diff(x)
    vals = np.array([gammas[k][0] - 1.0 for k in m])
    errs = np.array([gammas[k][1] for k in m])
    return float(w @ vals), float(math.sqrt(float(np.sum((w * errs) ** 2))))


def table_iv_difference(t: dict, lo: float = 1.0, hi: float = 3.0) -> tuple[float, float]:
    """ln γ(hi) - ln γ(lo) from the printed points of Mester's SI Table IV (publication rule 8)."""
    i, j = t["m_mol_per_kg"].index(lo), t["m_mol_per_kg"].index(hi)
    return t["ln_gamma"][j] - t["ln_gamma"][i], math.hypot(t["ln_gamma_err"][i], t["ln_gamma_err"][j])


# -- the analysis ---------------------------------------------------------------------------------------------------


def tdf(traj, k_max: float, form: str) -> dict:
    from ucmd_analysis.thermodynamic_factor import thermodynamic_factor

    try:
        r = thermodynamic_factor(traj, "Na", "Cl", k_max_nm=k_max, n_blocks=N_BLOCKS, form=form)
    except ValueError as e:  # a refusal is a result, recorded as such
        return {"refused": str(e)}
    newman = {k: r["TDF_newman"][k] for k in ("mean", "sem", "whole_run")}
    return {"TDF_molal": r["TDF_molal"], "TDF_newman": newman, "nu_e_cm3_per_mol": r["nu_e_cm3_per_mol"],
            "_meta": r["_meta"]}  # fmt: skip


def analysed_frames(path: Path):
    from ucmd_analysis.io import read_h5md

    traj = read_h5md(path, stride=STRIDE)
    keep = int(np.searchsorted(traj.times_ps, SKIP_PS))
    return read_h5md(path, start=keep * STRIDE, stride=STRIDE)


def analyse_trajectory(traj, scan=SCAN) -> dict:
    out: dict = {"frames": len(traj), "t_ps": [float(traj.times_ps[0]), float(traj.times_ps[-1])]}
    for k, form in ((K_MAX, "matrix"), *scan):
        key = f"{form}_k{k:g}"
        if key not in out:
            out[key] = tdf(traj, k, form)
    n_water = traj.system.species["water"].count
    out["volume_per_500_water_nm3"] = float(traj.volumes_nm3().mean()) * 500 / n_water
    return out


def judge(name: str, out: dict, length_ns: float) -> dict:
    """The criterion for one analysed run (README §6 items 1 and 2), or why it is not judged. Blocks refused as too
    short: the run is continued (criterion of 2026-11-27); still refused at the cap of 102 ns, "not resolved"."""
    primary = out[PRIMARY]
    if "refused" in primary:
        if length_ns >= MAX_NS - 1e-9:
            return {"verdict": f"not resolved: still refused at {MAX_NS:g} ns: {primary['refused']}"}
        return {"verdict": f"not judged: {primary['refused']}"}
    if not out.get("T_com_valid", False):
        return {"verdict": "not judged: T_com not within 2 SE or 0.5 K of T0 (ADR 0020 item 2)"}
    g = reference()[JUDGED[name]]
    t = primary["TDF_molal"]
    return verdict(t["whole_run"], t["sem"], g["value"], g["uncertainty"], name in PRECISION)


def analyse_run(name: str, run: Path, table_iv: dict, length: float) -> dict:
    path = run / "out/trajectory.h5"
    out = analyse_trajectory(analysed_frames(path))
    temps = rigid.velocity_temperatures(str(path), SKIP_PS)
    out["T_com_K"] = {"mean": float(np.mean(temps["T_com_K"])), "se": rigid.block_se(temps["T_com_K"])}
    out["T_com_valid"] = rigid.within(out["T_com_K"]["mean"] - T0_K, out["T_com_K"]["se"])
    n_water, n_salt = temps["counts"]["water"], temps["counts"]["Na"]
    rows = [i for i, (ns, nw) in enumerate(zip(table_iv["N_NaCl"], table_iv["N_water"], strict=True))
            if nw == 500 and ns * n_water == 500 * n_salt]  # fmt: skip
    if rows:
        out["mester_V_nm3"] = table_iv["V_nm3"][rows[0]]
        out["volume_difference_pct"] = 100 * (out["volume_per_500_water_nm3"] / out["mester_V_nm3"] - 1)
        big = abs(out["volume_difference_pct"]) > 0.5
        out["volume_reading"] = "model or protocol difference" if big else "within 0.5 %"
    if name in JUDGED:
        out["criterion"] = judge(name, out, length)
    return out


def run_dir(name: str) -> Path:
    return HERE / "runs" / name


def finished(name: str) -> bool:
    """Outputs complete for the run's run.toml (tools/study/run_complete.py, studies/README.md rule 6)."""
    check = HERE.parents[1] / "tools/study/run_complete.py"
    return subprocess.run([sys.executable, str(check), str(run_dir(name))], check=False, capture_output=True).returncode == 0


def length_ns(name: str) -> float:
    run = tomllib.loads((run_dir(name) / "run.toml").read_text())["run"]
    return run["steps"] * run["timestep_fs"] * 1e-6


def provenance() -> dict:
    import ucmd_analysis

    src = Path(ucmd_analysis.__file__).resolve().parent
    git = subprocess.run(["git", "-C", str(src), "rev-parse", "HEAD"], check=False, capture_output=True, text=True)
    return {"ucmd_analysis": ucmd_analysis.__version__, "ucmd_analysis_commit": git.stdout.strip() or None,
            "script": "studies/2026-12-27_a17-nacl-jc-spce-baoab/analyze.py"}  # fmt: skip


def reported(runs: dict, table: dict) -> dict:
    """README §7: reported, not used for the verdict."""
    rep: dict = {}
    a, b = (runs.get(n, {}).get(PRIMARY, {}).get("TDF_molal") for n in SIZE_CHECK)
    if a and b:
        rep["size_check_2000_minus_4000"] = {"difference": a["whole_run"] - b["whole_run"],
                                             "combined_se": math.hypot(a["sem"], b["sem"])}  # fmt: skip
    ours = {MOLALITY[n]: (r[PRIMARY]["TDF_molal"]["whole_run"], r[PRIMARY]["TDF_molal"]["sem"])
            for n, r in runs.items() if n in JUDGED and "TDF_molal" in r.get(PRIMARY, {})}  # fmt: skip
    if len(ours) == len(JUDGED):
        ref = {float(k): (v["value"], 0.0) for k, v in reference().items()}
        rep["ln_gamma_3_minus_1"] = {
            "ours_trapezoid": trapezoid_ln_gamma(ours),
            "reference_fit_same_rule": trapezoid_ln_gamma(ref)[0],  # the rule's own bias, shown beside it
            "table_IV_points": table_iv_difference(table),
        }
    return rep


def main_verdict() -> dict:
    table = ledger_table_iv()
    step0_file = HERE / "result" / "step0.json"
    step0 = json.loads(step0_file.read_text()) if step0_file.exists() else {}
    result: dict = {"reference": reference(), "step0_passed": step0.get("passed"), "runs": {},
                    "provenance": provenance()}  # fmt: skip
    for name in MOLALITY:
        if not (run_dir(name) / "run.toml").exists() or not finished(name):
            result["runs"][name] = {"state": "not finished"}
            continue
        n = length_ns(name)
        result["runs"][name] = {"length_ns": n, **analyse_run(name, run_dir(name), table, n)}
    verdicts = {n: r["criterion"]["verdict"] for n, r in result["runs"].items() if "criterion" in r}
    result["verdicts"] = verdicts
    result["verdict"] = overall(result["step0_passed"], verdicts)
    result["reported"] = reported(result["runs"], table)
    out = HERE / "result" / "result.json"
    out.parent.mkdir(exist_ok=True)
    out.write_text(json.dumps(result, indent=1) + "\n")
    return result


def main_extension(name: str) -> str:
    """Only the SE leaves this function (README §5.3)."""
    r = tdf(analysed_frames(run_dir(name) / "out/trajectory.h5"), K_MAX, "matrix")
    refused = "refused" in r
    se = None if refused else float(r["TDF_molal"]["sem"])
    del r
    done = length_ns(name)
    decision = extension_decision(name, se, refused, done)
    out = HERE / "result" / f"extension_{name}.json"
    out.parent.mkdir(exist_ok=True)
    record = json.loads(out.read_text()) if out.exists() else {"system": name, "checks": []}
    record["checks"].append({"length_ns": done, "se": se, "refused": refused, "decision": decision})
    out.write_text(json.dumps(record, indent=1) + "\n")
    return decision


def main(argv: list[str]) -> int:
    match argv:
        case ["verdict"]:
            r = main_verdict()
            print(json.dumps({"verdicts": r["verdicts"], "verdict": r["verdict"]}, indent=1))
        case ["extension", name] if name in MOLALITY:
            print(main_extension(name))
        case _:
            print(__doc__, file=sys.stderr)
            return 2
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
