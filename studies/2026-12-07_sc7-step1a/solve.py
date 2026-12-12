"""SC-7 solve (design §4 item 3): the (s_eps, s_sigma) at which the linear model of the map meets both targets.

    ucmd-analysis/.venv/bin/python studies/2026-12-07_sc7-step1a/solve.py \
        result/step1a.json result/place_1b.json result/solve.json

The rule is README "Solve", fixed before any step-1a liquid result was read:

- Local linear model at the base point (s_eps_1b, 1.00). Its values and the s_eps derivatives come from the step-1a
  segment that brackets s_eps_1b (the same piecewise-linear interpolation that placed step 1b); the s_sigma derivatives
  are the finite difference between step 1b and the base point.
- Solve the 2 x 2 system for both targets (rho from the ledger, dH_vap 40.5 kJ/mol). The candidate is rounded to three
  digits, as step 1b was.
- The candidate counts only if it lies inside the map: s_eps within the step-1a range and s_sigma within [0.98, 1.00].
  Otherwise the solution is the next map point (design §4 item 3: one more map point before solving).
- Uncertainty: Monte Carlo over the map points' standard errors (independent normal draws, fixed seed).

Nothing here starts a run. The three-seed confirmation (design §4 item 4) goes to the author with this result.
"""

from __future__ import annotations

import itertools
import json
import random
import statistics
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

from analyze import DH_TARGET, DH_TOL, analyze_point, rho_target_from_ledger

STEP1B = HERE.parent / "2026-12-07_sc7-step1b"
STEP1B_GAS = HERE.parent / "2026-12-07_sc7-step1b-gas"
S_SIGMA_BASE = 1.00
S_DIGITS = 3
N_MC = 4000
MC_SEED = 20261274
QUANTITIES = (("rho_g_cm3", "rho_se_g_cm3"), ("dh_vap_kjmol", "dh_vap_se_kjmol"))


def bracket(points: list[dict], s_eps: float) -> tuple[dict, dict]:
    """The two step-1a points (s_sigma 1.00) whose s_eps interval contains s_eps."""
    pts = sorted(points, key=lambda p: p["s_eps"])
    for p0, p1 in itertools.pairwise(pts):
        if p0["s_eps"] <= s_eps <= p1["s_eps"]:
            return p0, p1
    raise ValueError(f"s_eps {s_eps} lies outside the step-1a map")


def local_model(p0: dict, p1: dict, p1b: dict) -> tuple[list[float], list[list[float]]]:
    """f(base) and the Jacobian d(rho, dH)/d(s_eps, s_sigma) at the base point (p1b's s_eps, 1.00)."""
    e = p1b["s_eps"]
    w = (e - p0["s_eps"]) / (p1["s_eps"] - p0["s_eps"])
    f0, jac = [], []
    for q, _ in QUANTITIES:
        base = p0[q] + w * (p1[q] - p0[q])
        d_eps = (p1[q] - p0[q]) / (p1["s_eps"] - p0["s_eps"])
        d_sigma = (p1b[q] - base) / (p1b["s_sigma"] - S_SIGMA_BASE)
        f0.append(base)
        jac.append([d_eps, d_sigma])
    return f0, jac


def solve_2x2(
    f0: list[float], jac: list[list[float]], base: tuple[float, float], target: list[float]
):
    """(s_eps, s_sigma) with f0 + J (x - base) = target; None if J is singular."""
    (a, b), (c, d) = jac
    det = a * d - b * c
    if det == 0:
        return None
    r0, r1 = target[0] - f0[0], target[1] - f0[1]
    return base[0] + (d * r0 - b * r1) / det, base[1] + (a * r1 - c * r0) / det


def solve(points: list[dict], p1b: dict, rho_target: float) -> dict:
    target = [rho_target, DH_TARGET]
    p0, p1 = bracket(points, p1b["s_eps"])
    f0, jac = local_model(p0, p1, p1b)
    base = (p1b["s_eps"], S_SIGMA_BASE)
    sol = solve_2x2(f0, jac, base, target)
    if sol is None:
        return {
            "candidate": False,
            "reason": "singular Jacobian: the map does not determine both factors",
        }
    s_eps, s_sigma = sol

    rng = random.Random(MC_SEED)
    draws = []
    for _ in range(N_MC):
        pert = [{**p, **{q: rng.gauss(p[q], p[se]) for q, se in QUANTITIES}} for p in (p0, p1, p1b)]
        s = solve_2x2(*local_model(*pert), base, target)
        if s is not None:
            draws.append(s)
    sd_eps = statistics.stdev(d[0] for d in draws)
    sd_sigma = statistics.stdev(d[1] for d in draws)

    eps_range = (min(p["s_eps"] for p in points), max(p["s_eps"] for p in points))
    sigma_range = (min(p1b["s_sigma"], S_SIGMA_BASE), max(p1b["s_sigma"], S_SIGMA_BASE))
    inside = eps_range[0] <= s_eps <= eps_range[1] and sigma_range[0] <= s_sigma <= sigma_range[1]
    out = {
        "candidate": inside,
        "s_eps": round(s_eps, S_DIGITS),
        "s_sigma": round(s_sigma, S_DIGITS),
        "s_eps_unrounded": s_eps,
        "s_sigma_unrounded": s_sigma,
        "s_eps_sd": sd_eps,
        "s_sigma_sd": sd_sigma,
        "mc": {"n": N_MC, "seed": MC_SEED, "used": len(draws)},
        "base": {"s_eps": base[0], "s_sigma": base[1], "rho_g_cm3": f0[0], "dh_vap_kjmol": f0[1]},
        "jacobian": {
            "drho_ds_eps": jac[0][0],
            "drho_ds_sigma": jac[0][1],
            "ddh_ds_eps": jac[1][0],
            "ddh_ds_sigma": jac[1][1],
        },
        "targets": {"rho_g_cm3": rho_target, "dh_vap_kjmol": DH_TARGET, "dh_vap_tol": DH_TOL},
        "map": {"s_eps": list(eps_range), "s_sigma": list(sigma_range)},
        "points_used": [p0, p1, p1b],
    }
    out["reason"] = (
        "inside the map: the candidate for the three-seed confirmation (design §4 item 4), the author's step"
        if inside
        else "outside the map: the solution is the next map point (design §4 item 3), not a candidate"
    )
    return out


def main(step1a_path: str, place_path: str, out_path: str) -> int:
    step1a = json.loads(Path(step1a_path).read_text())
    place = json.loads(Path(place_path).read_text())
    if not place.get("go"):
        raise SystemExit("step 1b was not placed: nothing to solve")
    rho_target = rho_target_from_ledger()
    p1b = analyze_point("1b", place["s_eps"], place["s_sigma"], STEP1B, STEP1B_GAS, rho_target)
    result = solve(list(step1a["points"].values()), p1b, rho_target)
    Path(out_path).write_text(json.dumps(result, indent=1) + "\n")
    print(json.dumps({k: result[k] for k in ("candidate", "s_eps", "s_sigma", "reason")}))
    return 0


if __name__ == "__main__":
    sys.exit(main(*sys.argv[1:4]))
