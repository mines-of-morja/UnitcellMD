"""SC-7 step 1a: density and dH_vap of EMC against s_eps (s_sigma = 1.00). Run with ucmd-analysis's venv (constants).

    ucmd-analysis/.venv/bin/python studies/2026-12-07_sc7-step1a/analyze.py result/step1a.json

dH_vap = <U_gas> - <U_liq>/N + RT, as step 0 (studies/2026-11-27_emc-dhvap-baseline). Liquid: one run per map point,
0.5-2 ns, its error from 5 blocks; gas: three seeds, 0.5-10 ns, the error over seeds. Density: total mass of the
package over <V> of the same window.

Targets (fixed before the fit, design §2 and §7): rho = oh2018_table1_emc_density_nd (ledger) and dH_vap = 40.5 +- 1.0
kJ/mol (Q1, the author's decision of 2026-11-28). The interpolations below say where step 1b's sigma point goes; they
choose no parameter. The fit is design §4 item 3 (step 1b and the solve), not this script.
"""

from __future__ import annotations

import itertools
import json
import math
import statistics
import sys
from pathlib import Path

from ucmd_analysis.constants import AMU_IN_G, GAS_CONSTANT_KJ_PER_MOL_K, NM_IN_M

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
GAS = HERE.parent / "2026-12-07_sc7-step1a-gas"
LEDGER = ROOT / "docs/research/summary/literature.json"
RHO_KEY = "oh2018_table1_emc_density_nd"
DH_TARGET, DH_TOL = 40.5, 1.0  # kJ/mol, docs/design/SC-7-emc-refit.md §7 Q1 (c)
T_K = 298.15
TAGS = {"e100": 1.00, "e085": 0.85, "e070": 0.70}
SEEDS = (1, 2, 3)
LIQ_SKIP_PS, LIQ_END_PS = 500.0, 2000.0
GAS_SKIP_PS, GAS_END_PS = 500.0, 10000.0
N_BLOCKS = 5
CM3_PER_NM3 = (NM_IN_M * 1e2) ** 3


def read_thermo(
    path: Path, skip_ps: float, end_ps: float, columns: tuple[str, ...]
) -> dict[str, list[float]]:
    """Columns of a thermo table inside (skip_ps, end_ps]; a restarted run may repeat rows (the last one wins)."""
    rows: dict[int, list[float]] = {}
    with path.open() as fh:
        names = fh.readline().lstrip("# ").strip().split("\t")
        idx = [names.index(c) for c in ("step", "time_ps", *columns)]
        for line in fh:
            f = line.rstrip("\n").split("\t")
            rows[int(f[idx[0]])] = [float(f[i]) for i in idx[1:]]
    ordered = [rows[k] for k in sorted(rows)]
    if not ordered or ordered[-1][0] < end_ps - 1e-3:
        raise SystemExit(f"{path}: not finished")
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


def crossing(xs: list[float], ys: list[float], target: float) -> float | None:
    """x where the piecewise-linear y(x) through the sorted points meets target; None outside the map."""
    pts = sorted(zip(xs, ys))
    for (x0, y0), (x1, y1) in itertools.pairwise(pts):
        if (y0 - target) * (y1 - target) <= 0 and y1 != y0:
            return x0 + (target - y0) * (x1 - x0) / (y1 - y0)
    return None


def quadratic_crossing(xs: list[float], ys: list[float], target: float) -> float | None:
    """The same through the quadratic of three points (a check of the map's non-linearity, design §4 item 3)."""
    if len(xs) != 3:
        return None
    (x0, x1, x2), (y0, y1, y2) = xs, ys
    a = ((y2 - y0) / (x2 - x0) - (y1 - y0) / (x1 - x0)) / (x2 - x1)
    b = (y1 - y0) / (x1 - x0) - a * (x0 + x1)
    c = y0 - a * x0**2 - b * x0 - target
    if abs(a) < 1e-15:
        return -c / b if b else None
    disc = b * b - 4 * a * c
    if disc < 0:
        return None
    roots = [(-b + s * math.sqrt(disc)) / (2 * a) for s in (1, -1)]
    inside = [r for r in roots if min(xs) - 0.1 <= r <= max(xs) + 0.1]
    return min(inside, key=lambda r: abs(r - statistics.fmean(xs))) if inside else None


def rho_target_from_ledger() -> float:
    return json.loads(LEDGER.read_text())["entries"][RHO_KEY]["value"]["rho_g_cm3"]


def analyze_point(
    tag: str, s_eps: float, s_sigma: float, liquid_dir: Path, gas_dir: Path, rho_target: float
) -> dict:
    """rho and dH_vap of one map point: liquid emc_TAG in liquid_dir, gas gas_TAG_s1..s3 in gas_dir."""
    mass, n = package_mass_and_count(liquid_dir / "packages" / f"emc_{tag}.ucsys")
    cols = ("potential_kjmol", "volume_nm3")
    liq = read_thermo(
        liquid_dir / f"runs/emc_{tag}/T25C/out/thermo.tsv", LIQ_SKIP_PS, LIQ_END_PS, cols
    )
    rho_series = [mass * AMU_IN_G / (v * CM3_PER_NM3) for v in liq["volume_nm3"]]
    rho, rho_se = block_mean_se(rho_series)
    u_liq, u_liq_se = block_mean_se([u / n for u in liq["potential_kjmol"]])
    gas_files = [gas_dir / f"runs/gas_{tag}_s{s}/T25C/out/thermo.tsv" for s in SEEDS]
    gas = [
        statistics.fmean(
            read_thermo(f, GAS_SKIP_PS, GAS_END_PS, ("potential_kjmol",))["potential_kjmol"]
        )
        for f in gas_files
    ]
    u_gas, u_gas_se = statistics.fmean(gas), statistics.stdev(gas) / math.sqrt(len(gas))
    return {
        "s_eps": s_eps,
        "s_sigma": s_sigma,
        "rho_g_cm3": rho,
        "rho_se_g_cm3": rho_se,
        "rho_rel_to_target": rho / rho_target - 1,
        "u_liq_per_molecule_kjmol": u_liq,
        "u_gas_kjmol": gas,
        "dh_vap_kjmol": dh_vap(u_gas, u_liq, T_K),
        "dh_vap_se_kjmol": math.hypot(u_liq_se, u_gas_se),
    }


def main(out_path: str) -> None:
    rho_target = rho_target_from_ledger()
    points = {
        tag: analyze_point(tag, s_eps, 1.0, HERE, GAS, rho_target) for tag, s_eps in TAGS.items()
    }
    xs = [p["s_eps"] for p in points.values()]
    dh = [p["dh_vap_kjmol"] for p in points.values()]
    rho = [p["rho_g_cm3"] for p in points.values()]
    out = {
        "targets": {
            "rho_g_cm3": rho_target,
            "rho_source": RHO_KEY,
            "dh_vap_kjmol": DH_TARGET,
            "dh_vap_tol": DH_TOL,
        },
        "points": points,
        "s_eps_at_dh_target": {
            "linear": crossing(xs, dh, DH_TARGET),
            "quadratic": quadratic_crossing(xs, dh, DH_TARGET),
        },
        "s_eps_at_rho_target_sigma_1": {
            "linear": crossing(xs, rho, rho_target),
            "quadratic": quadratic_crossing(xs, rho, rho_target),
        },
        "note": "map of step 1a; s_eps at the dH target is where step 1b's s_sigma = 0.98 point goes (design §6 item 1)",
    }
    Path(out_path).parent.mkdir(parents=True, exist_ok=True)
    Path(out_path).write_text(json.dumps(out, indent=1) + "\n")
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main(sys.argv[1])
