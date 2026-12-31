"""Which term of M1's neat DMC slows it, and how much? The readings of README.md section 4, written before the runs.

    HDF5_USE_FILE_LOCKING=FALSE ucmd-analysis/.venv/bin/python <this file> --step2 RESULT.json [--data DIR] [--out FILE]

DIR (~/ucmd-runs) holds 2026-12-31_m1-neat-dmc/m1 and 2026-12-31_m1-dmc-sensitivity/<arm>, each with cohesion.json from
cohesion.py. D is the box value: all arms have the same box within 0.7 %, so the finite-size correction is the same factor
to first order. A viscosity that is only a lower bound is left out.
"""

import argparse
import importlib.util
import json
import math
import sys
import tomllib
from pathlib import Path

HERE = Path(__file__).resolve().parent
NEAT = HERE.parent / "2026-12-31_m1-neat-dmc"
# measured, 298.15 K; used to state the size of the gap, never to choose a parameter (ADR 0027)
MEASURED = {
    "D_1e-9_m2_s": 2.48,  # nmr_uchida2021_diffusion_ec_dmc, x_EC = 0
    "dHvap_kJ_mol": 38.02,  # kozlova2008_table1_dmc_dhvap
    "rho_g_cm3": 1.0633,  # density_dmc_pereiro2004
}
RHO_OUTSIDE = 1.078  # Wei, Weldon & Wang 2026, Table 1, the parameters of M1
N_SE = 2.0


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def log_ratio(a, b):
    """ln(a/b) and its error, for (value, error) pairs."""
    return math.log(a[0] / b[0]), math.hypot(a[1] / a[0], b[1] / b[0])


def third(part, gap):
    """The rule of thirds of decisive-tests.md."""
    share = part / gap
    return "two thirds or more" if share >= 2 / 3 else "one third or less" if share <= 1 / 3 else "a part"


def reading(rows, step2=None):
    """rows: per arm D (value, error), rho, u (value, error; more negative = more cohesive), and eta where it was run."""
    m1, out = rows["m1"], {"arms": {}}
    for name, r in rows.items():
        if name == "m1":
            continue
        x, se = log_ratio(r["D"], m1["D"])
        a = {"lnD_ratio": [x, se], "resolved": abs(x) > N_SE * se, "less_cohesive_by_kJ_mol": r["u"][0] - m1["u"][0]}
        if r.get("eta") and m1.get("eta"):
            y, sy = log_ratio(m1["eta"], r["eta"])
            a["ln_eta_M1_over_arm"] = [y, sy]
            a["viscosity_goes_as_1_over_D"] = abs(y - x) <= N_SE * math.hypot(se, sy)
        out["arms"][name] = a
    arms = out["arms"]

    if {"lj090", "q114"} <= arms.keys():
        s0 = m1["D"][1] / m1["D"][0]
        s, own, du = {}, {}, {}
        for k in ("lj090", "q114"):
            du[k] = arms[k]["less_cohesive_by_kJ_mol"]
            s[k] = arms[k]["lnD_ratio"][0] / du[k]
            own[k] = rows[k]["D"][1] / rows[k]["D"][0] / du[k]
        diff = s["q114"] - s["lj090"]
        se = math.sqrt(own["lj090"] ** 2 + own["q114"] ** 2 + (s0 * (1 / du["lj090"] - 1 / du["q114"])) ** 2)
        same = abs(diff) <= N_SE * se
        out["slope_per_kJ_mol"] = {
            **{k: [s[k], math.hypot(own[k], s0 / du[k])] for k in s},
            "difference": [diff, se],
            "verdict": "at one density, speed follows the cohesion, whichever term makes it"
            if same
            else "at one density, charges and LJ terms act differently per kJ/mol; 'too cohesive' is not the whole cause",
        }
    if "rho098" in arms:
        dln = math.log(rows["rho098"]["rho"] / m1["rho"])
        x, se = arms["rho098"]["lnD_ratio"]
        n = x / dln
        out["density"] = {
            "exponent_dlnD_dlnrho": [n, se / abs(dln)],
            "part_of_M1s_density_error": n * math.log(MEASURED["rho_g_cm3"] / m1["rho"]),
            "D_M1_at_the_outside_density": m1["D"][0] * (RHO_OUTSIDE / m1["rho"]) ** n,
        }
    gap = math.log(MEASURED["D_1e-9_m2_s"] / m1["D_YH"][0]) if m1.get("D_YH") else None
    if gap:
        out["gap_lnD"] = gap
        if "tors050" in arms:
            arms["tors050"]["share_of_gap"] = third(arms["tors050"]["lnD_ratio"][0], gap)
    if gap and step2 and "slope_per_kJ_mol" in out and "density" in out:
        h = step2["species"]["dmc"]["models"]["m1"]["dh_vap_md_kJ_mol"][0]
        excess = h - MEASURED["dHvap_kJ_mol"]
        part = out["density"]["part_of_M1s_density_error"]
        sums = {k: s[k] * excess + part for k in s}
        words = {third(v, gap) for v in sums.values()}
        out["sum"] = {
            "excess_dHvap_kJ_mol": excess,
            "predicted_lnD": sums,
            "verdict": {
                frozenset({"two thirds or more"}): "supported for DMC: cohesion and density carry the slowness",
                frozenset({"one third or less"}): "REFUTED for DMC: cohesion and density do not carry the slowness",
            }.get(frozenset(words), "undecided: a part, or it depends on the term"),
        }
    return out


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--data", type=Path, default=Path.home() / "ucmd-runs")
    ap.add_argument("--step2", type=Path, help="result.json of studies/2026-12-31_cohesion-step2")
    ap.add_argument("--out", type=Path, default=HERE / "result/result.json")
    a = ap.parse_args()
    neat = load("neat_dmc", NEAT / "analyze.py")
    plan = tomllib.loads((HERE / "plan.toml").read_text())
    todo = {"m1": (a.data / NEAT.name / "m1", tomllib.loads((NEAT / "plan.toml").read_text()))}
    todo |= {k: (a.data / HERE.name / k, plan) for k in plan["arms"]}
    rows, full = {}, {}
    for name, (data, p) in todo.items():
        if not (data / "cohesion.json").is_file():
            print(f"{name}: no cohesion.json, left out", file=sys.stderr)
            continue
        full[name] = r = neat.arm(data, p)
        if not r["complete"]:
            print(f"{name}: a run is missing or failed the temperature check, left out", file=sys.stderr)
            continue
        doc = json.loads((data / "packages/nvt.ucsys/system.json").read_text())
        (mol,), (comp,) = doc["molecule_types"].values(), doc["components"]
        mass = sum(x["mass_amu"] for x in mol["atoms"]) * comp["count"]
        volume = math.prod(doc["cell_nm"][i][i] for i in range(3))
        eta = r["viscosity"]
        rows[name] = {
            "D": r["D_box_1e-9_m2_s"],
            "D_YH": r.get("D_YH_1e-9_m2_s"),
            "rho": mass * 1.66053906892e-3 / volume,
            "u": json.loads((data / "cohesion.json").read_text())["u_kJ_mol"]["total"],
            "eta": [eta["eta_mPa_s"], eta["eta_sd_mPa_s"]] if "eta_mPa_s" in eta and not eta["lower_bound"] else None,
        }
    if "m1" not in rows:
        sys.exit("test 1 has no complete result yet: nothing to compare with")
    res = {"rows": rows, "reading": reading(rows, json.loads(a.step2.read_text()) if a.step2 else None), "runs": full}
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(json.dumps(res, indent=1) + "\n")
    print(json.dumps(res["reading"], indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
