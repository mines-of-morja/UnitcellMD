"""Cohesion step 2: relaxed dH_vap and density of the charge variants, against step 0's fixed-structure values.

    ucmd-analysis/.venv/bin/python studies/2026-12-31_cohesion-step2/analyze.py [--studies DIR] [--out FILE]

Rules: README.md "Rules", fixed on 2026-12-31 before any step-2 number; proposed, pending the author.

dH_vap = <U_gas> - <U_liq>/N + RT, as SC-7 (studies/2026-12-07_sc7-step1a/analyze.py). Liquid: one run per variant,
0.5-2 ns, its error from 5 blocks; gas: three seeds, 0.5-10 ns, the error over seeds. Density: the package's mass over
<V> of the same window. EMC's M1 control is SC-7's e100 point (same source box, same protocol), read from its result.

Run data are read from the four study folders under --studies (default: the environment's UCMD_STEP2_DATA, else
this repository's studies/; the queue jobs use $HOME/ucmd-runs, README "Run"). The result goes to result/result.json. A missing or unfinished run gives numbers for the rest and no
verdict (as step 0).
"""

from __future__ import annotations

import argparse
import json
import math
import os
import statistics
from pathlib import Path

from ucmd_analysis.constants import AMU_IN_G, GAS_CONSTANT_KJ_PER_MOL_K, NM_IN_M

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
STEP0 = ROOT / "studies/2026-12-23_cohesion-step0/result.json"
SC7 = ROOT / "studies/2026-12-07_sc7-step1a/result/step1a.json"
TARGETS = ROOT / "docs/research/targets/targets.json"

CHARGE_FACTOR = 1.14  # B1 (make_packages.py): LigParGen's 1.14*CM1A-LBCC
SEEDS = (1, 2, 3)
LIQ_SKIP_PS, LIQ_END_PS = 500.0, 2000.0
GAS_SKIP_PS, GAS_END_PS = 500.0, 10000.0
N_BLOCKS = 5
CM3_PER_NM3 = (NM_IN_M * 1e2) ** 3
STATUS = "proposed, pending the author (fixed 2026-12-31, before any step-2 number)"

# key: (step-0 species, targets.json system, T_C, liquid study, gas study, models)
SPECIES = {
    "emc": ("EMC", "EMC (neat)", 25, "2026-12-31_cohesion-step2", "2026-12-31_cohesion-step2-gas", ("m1", "b1", "b2")),
    "dmc": ("DMC", "DMC (neat)", 25, "2026-12-31_cohesion-step2", "2026-12-31_cohesion-step2-gas", ("m1", "b1", "b2")),
    "ec": ("EC", "EC (neat)", 39, "2026-12-31_cohesion-step2-ec", "2026-12-31_cohesion-step2-ec-gas", ("m0", "b1")),
}  # fmt: skip
RULE_SPECIES = ("emc", "dmc")  # R2a and R2b: the species of step 0b; EC is the control (R2d)


class NotFinished(Exception):
    """A run that is missing or has not reached the end of its window."""


def read_thermo(path: Path, skip_ps: float, end_ps: float, columns: tuple[str, ...]) -> dict[str, list[float]]:
    """Columns of a thermo table inside (skip_ps, end_ps]; a restarted run may repeat rows (the last one wins)."""
    if not path.is_file():
        raise NotFinished(f"{path}: missing")
    rows: dict[int, list[float]] = {}
    with path.open() as fh:
        names = fh.readline().lstrip("# ").strip().split("\t")
        idx = [names.index(c) for c in ("step", "time_ps", *columns)]
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) == len(names):  # a run that is still writing may end in a partial line
                rows[int(f[idx[0]])] = [float(f[i]) for i in idx[1:]]
    ordered = [rows[k] for k in sorted(rows)]
    if not ordered or ordered[-1][0] < end_ps - 1e-3:
        raise NotFinished(f"{path}: not finished")
    sel = [r for r in ordered if skip_ps < r[0] <= end_ps + 1e-9]
    out = {c: [r[i + 1] for r in sel] for i, c in enumerate(columns)}
    if not sel or not all(math.isfinite(x) for v in out.values() for x in v):
        raise SystemExit(f"{path}: no finite rows in the window")
    return out


def block_mean_se(x: list[float], n_blocks: int = N_BLOCKS) -> tuple[float, float]:
    """Mean and the standard error from n_blocks contiguous blocks (the remainder rows are dropped from the blocks)."""
    size = len(x) // n_blocks
    if size < 1:
        raise ValueError("fewer rows than blocks")
    means = [statistics.fmean(x[i * size : (i + 1) * size]) for i in range(n_blocks)]
    return statistics.fmean(x), statistics.stdev(means) / math.sqrt(n_blocks)


def dh_vap(u_gas: float, u_liq_per_molecule: float, t_k: float) -> float:
    """kJ/mol."""
    return u_gas - u_liq_per_molecule + GAS_CONSTANT_KJ_PER_MOL_K * t_k


def package_mass_and_count(pkg: Path) -> tuple[float, int]:
    """Total mass (amu) and molecule count of a one-component package."""
    doc = json.loads((pkg / "system.json").read_text())
    (comp,) = doc["components"]
    m = sum(a["mass_amu"] for a in doc["molecule_types"][comp["molecule_type"]]["atoms"])
    return m * comp["count"], comp["count"]


def md_point(studies: Path, key: str, model: str) -> dict:
    """dH_vap and density of one variant from its liquid and three gas runs."""
    _, _, t_c, liq_study, gas_study, _ = SPECIES[key]
    liq_dir, gas_dir = studies / liq_study, studies / gas_study
    if not (liq_dir / "packages" / f"{key}_{model}.ucsys").is_dir():
        raise NotFinished(f"{liq_dir}: no package {key}_{model}")
    mass, n = package_mass_and_count(liq_dir / "packages" / f"{key}_{model}.ucsys")
    cols = ("potential_kjmol", "volume_nm3")
    liq = read_thermo(liq_dir / f"runs/{key}_{model}/T{t_c}C/out/thermo.tsv", LIQ_SKIP_PS, LIQ_END_PS, cols)
    rho, rho_se = block_mean_se([mass * AMU_IN_G / (v * CM3_PER_NM3) for v in liq["volume_nm3"]])
    u_liq, u_liq_se = block_mean_se([u / n for u in liq["potential_kjmol"]])
    gas = [
        statistics.fmean(read_thermo(gas_dir / f"runs/gas_{key}_{model}_s{s}/T{t_c}C/out/thermo.tsv",
                                     GAS_SKIP_PS, GAS_END_PS, ("potential_kjmol",))["potential_kjmol"])
        for s in SEEDS
    ]  # fmt: skip
    u_gas, u_gas_se = statistics.fmean(gas), statistics.stdev(gas) / math.sqrt(len(gas))
    return {
        "source": f"{liq_study} + {gas_study}",
        "rho_g_cm3": [rho, rho_se],
        "u_liq_per_molecule_kJ_mol": [u_liq, u_liq_se],
        "u_gas_kJ_mol": [u_gas, u_gas_se],
        "u_gas_seeds_kJ_mol": gas,
        "dh_vap_md_kJ_mol": [dh_vap(u_gas, u_liq, t_c + 273.15), math.hypot(u_liq_se, u_gas_se)],
    }


def sc7_e100(sc7: dict) -> dict:
    """EMC's M1 control: SC-7 step 1a's e100 point (the same source box and protocol; liquid seed 20261270)."""
    p = sc7["points"]["e100"]
    if p["s_eps"] != 1.0 or p["s_sigma"] != 1.0:
        raise SystemExit("SC-7 e100 is not the unscaled M1 point")
    gas = p["u_gas_kjmol"]
    return {
        "source": "studies/2026-12-07_sc7-step1a/result/step1a.json, point e100",
        "rho_g_cm3": [p["rho_g_cm3"], p["rho_se_g_cm3"]],
        "u_liq_per_molecule_kJ_mol": [p["u_liq_per_molecule_kjmol"], None],
        "u_gas_kJ_mol": [statistics.fmean(gas), statistics.stdev(gas) / math.sqrt(len(gas))],
        "u_gas_seeds_kJ_mol": gas,
        "dh_vap_md_kJ_mol": [p["dh_vap_kjmol"], p["dh_vap_se_kjmol"]],
    }


def fixed_structure(step0: dict, species: str, model: str) -> dict:
    """Step 0's dH_vap at fixed structure (-u_inter + RT on M1's frames). EC's B1 was not computed in step 0: every
    charge scaled by s scales every Coulomb energy by s^2, so it is -(u_Coul / 1.14^2 + u_LJ) + RT of M0's terms
    (test_step2.py checks this rule on step 0's EMC and DMC B1 to 1e-9 kJ/mol). The error is step 0's error of
    u_inter (its error_kind); for the derived EC B1 it is not given (the frame terms are correlated)."""
    sp = step0["species"][species]
    if model in sp["models"]:
        m = sp["models"][model]
        return {"value": m["dh_vap_fixed_structure"], "se": m["inter"][1], "how": f"step 0 ({m['error_kind']})"}
    base = "m0" if "m0" in sp["models"] else "m1"
    if model != "b1":
        raise KeyError(f"{species} {model}: not in step 0")
    return {
        "value": b1_from_terms(sp["models"][base], sp["RT_kJ_mol"]),
        "se": None,
        "how": f"step 0's {base} terms, Coulomb / 1.14^2",
    }


def b1_from_terms(m: dict, rt: float) -> float:
    if m["induction"][0] != 0.0:
        raise ValueError("B1 by scaling needs a fixed-charge model")
    return -(m["coulomb"][0] / CHARGE_FACTOR**2 + m["lj"][0]) + rt


def target_row(targets: dict, system: str, quantity: str, t_c: float) -> dict | None:
    """The T7 row of `quantity` for `system` closest to t_c within 1 K, the primary row first."""
    rows = [r for r in targets["rows"] if r["target"] == "T7" and r["system"] == system
            and r["quantity"] == quantity and r["value"] is not None and abs(r["T_C"] - t_c) <= 1.0]  # fmt: skip
    if not rows:
        return None
    r = min(rows, key=lambda r: (not r["primary"], abs(r["T_C"] - t_c)))
    return {k: r.get(k) for k in ("value", "uncertainty", "kind", "T_C", "ledger_id")}


def side(x: float, target: float, band: float) -> str:
    return "within" if abs(x - target) <= band else ("above" if x > target else "below")


def rules(sp: dict, band: float, allowance: float, complete: bool) -> dict:
    """R2a, R2b and R2d (README "Rules") from the per-species tables; verdicts only when every run is in."""
    out: dict = {"status": STATUS, "complete": complete}
    r2a = {}
    for key in RULE_SPECIES:
        for v in ("b1", "b2"):
            r2a[f"{key}_{v}"] = sp[key]["models"][v].get("relaxation_r_kJ_mol")
    known = [abs(r) for r in r2a.values() if r is not None]
    out["R2a"] = {
        "rule": f"the allowance holds if |r_v| <= {allowance} kJ/mol for B1 and B2 of EMC and DMC, "
        "r_v = dH_vap(fixed, step 0) - dH_vap(MD, step 2)",
        "r_kJ_mol": r2a,
        "max_abs_r_kJ_mol": max(known) if known else None,
        "verdict": (("holds" if max(known) <= allowance else "does not hold") if complete else None),
    }
    r2b = {}
    for key in RULE_SPECIES:
        m = sp[key]["models"]["b2"]
        x = m.get("dh_vap_md_kJ_mol")
        r2b[key] = None if x is None else {
            "dh_vap_md": x[0], "minus_target": x[0] - sp[key]["target_dh_vap"]["value"],
            "side": side(x[0], sp[key]["target_dh_vap"]["value"], band) if complete else None}  # fmt: skip
    out["R2b"] = {
        "rule": f"B2 relaxed within +-{band} of the target: R1's charges alone could repair dH_vap; above: part of the "
        "excess is in the LJ or another term; below: R1's charges overshoot",
        "per_species": r2b,
    }
    b1 = {}
    for key in SPECIES:
        x = sp[key]["models"]["b1"].get("dh_vap_md_kJ_mol")
        b1[key] = None if x is None else side(x[0], sp[key]["target_dh_vap"]["value"], band)
    single = None
    if complete:
        single = "no single charge factor" if (
            b1["ec"] == "below" and b1["emc"] == "above" and b1["dmc"] == "above") else "not excluded by B1"  # fmt: skip
    out["R2d"] = {
        "rule": "if EC's B1 falls below its target - band while EMC's and DMC's B1 stay above theirs + band, no single "
        "charge factor fits the three carbonates",
        "b1_side": b1 if complete else {k: None for k in b1},
        "verdict": single,
    }
    return out


def analyze(studies: Path) -> dict:
    step0 = json.loads(STEP0.read_text())
    targets = json.loads(TARGETS.read_text())
    band = targets["bands"]["T7"]["dh_vap_absolute_kJ_mol"]
    allowance = step0["relaxation_allowance_kJ_mol"]["value"]
    complete = True
    species = {}
    for key, (s0, system, t_c, *_rest, models) in SPECIES.items():
        rows = {}
        for model in models:
            try:
                md = (
                    sc7_e100(json.loads(SC7.read_text()))
                    if (key, model) == ("emc", "m1")
                    else md_point(studies, key, model)
                )
            except NotFinished as exc:
                complete = False
                md = {"missing": str(exc)}
            fx = fixed_structure(step0, s0, model)
            row = {"dh_vap_fixed_kJ_mol": fx["value"], "dh_vap_fixed_se_kJ_mol": fx["se"], "fixed_how": fx["how"], **md}
            if "dh_vap_md_kJ_mol" in md:
                row["relaxation_r_kJ_mol"] = fx["value"] - md["dh_vap_md_kJ_mol"][0]
                md_se = md["dh_vap_md_kJ_mol"][1]
                row["relaxation_r_se_kJ_mol"] = None if fx["se"] is None else math.hypot(fx["se"], md_se)
            rows[model] = row
        tgt = target_row(targets, system, "enthalpy of vaporization", t_c)
        rho_t = target_row(targets, system, "density", t_c)
        ctrl = "m0" if "m0" in rows else "m1"
        for model, row in rows.items():
            if "dh_vap_md_kJ_mol" in row:
                row["dh_vap_md_minus_target"] = row["dh_vap_md_kJ_mol"][0] - tgt["value"]
                if rho_t:
                    row["rho_rel_to_target"] = row["rho_g_cm3"][0] / rho_t["value"] - 1
                if model != ctrl and "dh_vap_md_kJ_mol" in rows[ctrl]:
                    # the change of charges at fixed structure against the relaxed change, both from the control
                    row["differential_d_kJ_mol"] = (
                        (row["dh_vap_fixed_kJ_mol"] - rows[ctrl]["dh_vap_fixed_kJ_mol"])
                        - (row["dh_vap_md_kJ_mol"][0] - rows[ctrl]["dh_vap_md_kJ_mol"][0]))  # fmt: skip
        md_step0 = step0["species"][s0]["step_0a"].get("dh_vap_md")
        species[key] = {
            "T_C": t_c,
            "target_dh_vap": tgt,
            "target_density": rho_t,
            "control": ctrl,
            "step0_md_of_frames_kJ_mol": md_step0,  # protocol check: the run whose frames step 0 used
            "models": rows,
        }
    r1 = {}
    for key in RULE_SPECIES:
        r_b2 = species[key]["models"]["b2"].get("relaxation_r_kJ_mol")
        f_r1 = step0["species"][SPECIES[key][0]]["models"]["r1"]["dh_vap_fixed_structure"]
        if r_b2 is not None:
            est = f_r1 - r_b2
            r1[key] = {
                "dh_vap_fixed": f_r1,
                "minus_r_b2": est,
                "minus_target": est - species[key]["target_dh_vap"]["value"],
            }
    return {
        "study": "2026-12-31_cohesion-step2",
        "band_T7_kJ_mol": band,
        "relaxation_allowance_kJ_mol": step0["relaxation_allowance_kJ_mol"],
        "species": species,
        "rules": rules(species, band, allowance, complete),
        "r1_reread": {
            "note": "no verdict: R1's step-0 value minus B2's measured relaxation, assuming R1 relaxes as B2 (same q')",
            "per_species": r1,
        },
    }


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--studies", type=Path, default=Path(os.environ.get("UCMD_STEP2_DATA", HERE.parent)))
    ap.add_argument("--out", type=Path, default=HERE / "result" / "result.json")
    a = ap.parse_args()
    res = analyze(a.studies.resolve())
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(json.dumps(res, indent=1, allow_nan=False) + "\n")
    for key, sp in res["species"].items():
        for model, row in sp["models"].items():
            md = row.get("dh_vap_md_kJ_mol")
            md_s = f"{md[0]:6.2f} +- {md[1]:.2f}" if md else "missing"
            print(f"{key:3s} {model:2s}  fixed {row['dh_vap_fixed_kJ_mol']:6.2f}  MD {md_s}"
                  + (f"  r {row['relaxation_r_kJ_mol']:+.2f}" if "relaxation_r_kJ_mol" in row else ""))  # fmt: skip
    print(json.dumps({k: v.get("verdict") for k, v in res["rules"].items() if isinstance(v, dict)}))
    print(f"wrote {a.out}")


if __name__ == "__main__":
    main()
