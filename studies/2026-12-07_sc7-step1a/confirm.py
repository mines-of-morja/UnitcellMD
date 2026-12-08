"""SC-7 step 2: the three-seed confirmation of the solve's candidate (design §4 item 4).

    ucmd-builder/.venv/bin/python studies/2026-12-07_sc7-step1a/confirm.py make      # packages, if a candidate
    ucmd-analysis/.venv/bin/python studies/2026-12-07_sc7-step1a/confirm.py analyze  # result/confirm.json

The rule is README "Confirmation", fixed on 2026-12-08 before the solve had a result:
- `make` reads result/solve.json. Without a candidate it writes result/confirm.json with the reason and makes nothing.
  With one, it writes three identical liquids emc_c_s1..s3 (they differ only by name, so each run gets its own seed
  from the study driver) into ../2026-12-08_sc7-confirm and three gas copies gas_c_s1..s3 into
  ../2026-12-08_sc7-confirm-gas, with make_packages.make_point (same force-field change as steps 1a and 1b).
- `analyze`: per liquid seed rho and U_liq/N over 0.5-2 ns; U_gas the mean of the three gas seeds over 0.5-10 ns;
  dH_vap per liquid seed. The confirmation value is the mean over the three liquid seeds, its error the standard error
  over them (gas SE added in quadrature). Accepted if |rho/rho_target - 1| <= 0.3 % and |dH_vap - 40.5| <= 1.0 kJ/mol,
  both on the means. Per-seed values are reported, not judged.

The candidate is a model parameter only if it is accepted; the held-out checks of design §4 item 5 follow.
"""

from __future__ import annotations

import json
import math
import shutil
import statistics
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

CONFIRM = HERE.parent / "2026-12-08_sc7-confirm"
CONFIRM_GAS = HERE.parent / "2026-12-08_sc7-confirm-gas"
SOLVE = HERE / "result" / "solve.json"
OUT = HERE / "result" / "confirm.json"
TAG = "c"
LIQ_SEEDS = (1, 2, 3)
RHO_REL_TOL = 0.003
NOTE = "SC-7 step 2, three-seed confirmation of the solve's candidate (design §4 item 4); a parameter only if accepted"


def verdict(rho_rel: float, dh: float, dh_target: float, dh_tol: float) -> dict:
    """The acceptance rule of design §4 item 4 on the seed means."""
    rho_ok = abs(rho_rel) <= RHO_REL_TOL
    dh_ok = abs(dh - dh_target) <= dh_tol
    return {"rho_ok": rho_ok, "dh_vap_ok": dh_ok, "accepted": rho_ok and dh_ok}


def combine(seeds: list[dict], gas: list[float], t_k: float) -> dict:
    """Mean over liquid seeds; dH_vap = U_gas - U_liq/N + RT per seed (analyze.dh_vap)."""
    from analyze import dh_vap

    u_gas = statistics.fmean(gas)
    u_gas_se = statistics.stdev(gas) / math.sqrt(len(gas))
    dh = [dh_vap(u_gas, s["u_liq_per_molecule_kjmol"], t_k) for s in seeds]
    rho = [s["rho_g_cm3"] for s in seeds]
    n = len(seeds)
    return {
        "rho_g_cm3": statistics.fmean(rho),
        "rho_se_g_cm3": statistics.stdev(rho) / math.sqrt(n),
        "dh_vap_kjmol": statistics.fmean(dh),
        "dh_vap_se_kjmol": math.hypot(statistics.stdev(dh) / math.sqrt(n), u_gas_se),
        "dh_vap_per_seed_kjmol": dh,
        "u_gas_kjmol": gas,
    }


def make() -> int:
    solve = json.loads(SOLVE.read_text())
    if not solve.get("candidate"):
        OUT.write_text(
            json.dumps({"made": False, "reason": f"solve gave no candidate: {solve.get('reason')}"}, indent=1) + "\n"
        )
        print("no candidate: nothing made")
        return 0
    from make_packages import make_point

    s_eps, s_sigma = solve["s_eps"], solve["s_sigma"]
    make_point(TAG, s_eps, s_sigma, CONFIRM, CONFIRM_GAS, NOTE)
    src = CONFIRM / "packages" / f"emc_{TAG}.ucsys"
    for s in LIQ_SEEDS:
        dst = CONFIRM / "packages" / f"emc_{TAG}_s{s}.ucsys"
        if dst.exists():
            shutil.rmtree(dst)
        shutil.copytree(src, dst)
        doc = json.loads((dst / "system.json").read_text())
        doc["name"] = f"emc_{TAG}_s{s}"
        (dst / "system.json").write_text(json.dumps(doc, indent=1) + "\n")
    shutil.rmtree(src)
    OUT.write_text(json.dumps({"made": True, "s_eps": s_eps, "s_sigma": s_sigma}, indent=1) + "\n")
    print(f"made: s_eps {s_eps}, s_sigma {s_sigma}")
    return 0


def analyze() -> int:
    import analyze as a

    made = json.loads(OUT.read_text())
    if not made.get("made"):
        print("nothing to analyse:", made.get("reason"))
        return 0
    rho_target = a.rho_target_from_ledger()
    seeds = []
    for s in LIQ_SEEDS:
        name = f"emc_{TAG}_s{s}"
        mass, n = a.package_mass_and_count(CONFIRM / "packages" / f"{name}.ucsys")
        liq = a.read_thermo(
            CONFIRM / f"runs/{name}/T25C/out/thermo.tsv",
            a.LIQ_SKIP_PS,
            a.LIQ_END_PS,
            ("potential_kjmol", "volume_nm3"),
        )
        rho = statistics.fmean(mass * a.AMU_IN_G / (v * a.CM3_PER_NM3) for v in liq["volume_nm3"])
        u = statistics.fmean(x / n for x in liq["potential_kjmol"])
        seeds.append({"seed_run": name, "rho_g_cm3": rho, "u_liq_per_molecule_kjmol": u})
    gas = [
        statistics.fmean(
            a.read_thermo(
                CONFIRM_GAS / f"runs/gas_{TAG}_s{s}/T25C/out/thermo.tsv",
                a.GAS_SKIP_PS,
                a.GAS_END_PS,
                ("potential_kjmol",),
            )["potential_kjmol"]
        )
        for s in a.SEEDS
    ]
    res = combine(seeds, gas, a.T_K)
    rho_rel = res["rho_g_cm3"] / rho_target - 1
    out = {
        **made,
        "targets": {
            "rho_g_cm3": rho_target,
            "rho_source": a.RHO_KEY,
            "rho_rel_tol": RHO_REL_TOL,
            "dh_vap_kjmol": a.DH_TARGET,
            "dh_vap_tol": a.DH_TOL,
        },
        "seeds": seeds,
        **res,
        "rho_rel_to_target": rho_rel,
        **verdict(rho_rel, res["dh_vap_kjmol"], a.DH_TARGET, a.DH_TOL),
    }
    OUT.write_text(json.dumps(out, indent=1) + "\n")
    print(json.dumps({k: out[k] for k in ("s_eps", "s_sigma", "rho_rel_to_target", "dh_vap_kjmol", "accepted")}))
    return 0


if __name__ == "__main__":
    if len(sys.argv) != 2 or sys.argv[1] not in ("make", "analyze"):
        raise SystemExit("usage: confirm.py make|analyze")
    sys.exit(make() if sys.argv[1] == "make" else analyze())
