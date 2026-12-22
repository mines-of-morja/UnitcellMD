"""C0 gates as queue jobs (README §5): the next step starts only if this one passes.

    ucmd-analysis/.venv/bin/python studies/2026-12-12_pol-c0-neat-r0/gate.py arm-l      # D of arm L, before stage 1
    ucmd-analysis/.venv/bin/python studies/2026-12-12_pol-c0-neat-r0/gate.py density    # rho of stage 1, before stage 2

Run from the UnitcellMD root. Exit 0: pass, jobs submitted with --after start. Exit 1: fail; exit 3: inconclusive or a run
that is not healthy; both leave the following jobs waiting until somebody has looked. Intervals, windows and error rules
are those of README §4 and §5; nothing is tuned here. The numbers go to result/gate_<name>.json either way.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

STUDY = "2026-12-12_pol-c0-neat-r0"
T_K = 298.15  # the gate liquids EMC and DMC (README §5)
# OPLS&Pol, SI Tables 12 and 13, with the tolerances of README §5
RHO = {"emc_200": (1.0266, 0.007), "dmc_200": (1.0670, 0.007)}  # g/cm3
D = {"emc_200": (0.9150e-9, 0.20 * 0.9150e-9), "dmc_200": (1.5730e-9, 0.20 * 1.5730e-9)}  # m2/s
SKIP_D_PS = 10000.0  # README §4: D from the last 10 ns
SKIP_RHO_PS = 5000.0  # README §4: density from 5 to 10 ns
BLOCKS = 5
BETA = (0.9, 1.1)
LAST_STEP = {"arm-l": 20_000_000, "density": 10_000_000}
AMU_PER_NM3_IN_G_CM3 = 1.66053906660e-3  # CODATA 2018


def verdict(value: float, se: float, ref: float, tol: float) -> str:
    """README §5: pass inside the interval; fail outside by more than 2 SE; else, or with SE > tol/4, inconclusive."""
    if not (np.isfinite(value) and np.isfinite(se)):
        return "inconclusive"
    outside = abs(value - ref) - tol
    if outside > 2 * se:
        return "fail"
    if outside > 0 or se > tol / 4:
        return "inconclusive"
    return "pass"


def overall(verdicts: list[str], healthy: bool) -> str:
    if not healthy or not verdicts:
        return "inconclusive"
    if "fail" in verdicts:
        return "fail"
    return "pass" if all(v == "pass" for v in verdicts) else "inconclusive"


def read_thermo(path: Path) -> dict[str, np.ndarray]:
    with path.open() as fh:
        names = fh.readline().lstrip("# ").strip().split("\t")
        rows = np.loadtxt(fh, ndmin=2)
    return {n: rows[:, i] for i, n in enumerate(names)}


def health(th: dict[str, np.ndarray], last_step: int, temperature_K: float = T_K) -> list[str]:
    """README §4, "Health of every run"; an empty list is a healthy run. Means over the second half."""
    out = []
    if th["step"][-1] < last_step:
        out.append(f"last step {th['step'][-1]:.0f} of {last_step}")
    half = th["time_ps"] >= th["time_ps"][-1] / 2
    t = float(th["temperature_K"][half].mean())
    if not abs(t - temperature_K) <= 0.02 * temperature_K:
        out.append(f"temperature {t:.2f} K, target {temperature_K} K")
    td = float(th["drude_temperature_K"][half].mean())
    if not td < 2.0:
        out.append(f"Drude temperature {td:.2f} K, limit 2 K")
    dm = float(th["drude_max_distance_nm"].max())
    if not dm < 0.02:
        out.append(f"core-Drude distance {dm:.4f} nm, limit 0.02 nm")
    return out


def density(th: dict[str, np.ndarray], mass_amu: float) -> tuple[float, float]:
    """Mean density (g/cm3) after SKIP_RHO_PS and its standard error over BLOCKS blocks."""
    keep = th["time_ps"] > SKIP_RHO_PS
    rho = mass_amu * AMU_PER_NM3_IN_G_CM3 / th["volume_nm3"][keep]
    means = np.array([b.mean() for b in np.array_split(rho, BLOCKS)])
    return float(rho.mean()), float(means.std(ddof=1) / np.sqrt(BLOCKS))


def mass_amu(system: dict) -> float:
    types = system["molecule_types"]
    return float(sum(c["count"] * sum(a["mass_amu"] for a in types[c["molecule_type"]]["atoms"])
                     for c in system["components"]))  # fmt: skip


def diffusion_and_beta(traj: Path, skip_ps: float = SKIP_D_PS, temperature_K: float = T_K) -> dict:
    """D with its block error, and beta at six lags spread evenly in ln t over the fit window (README §4)."""
    import h5py
    from ucmd_analysis.io import read_h5md
    from ucmd_analysis.transport import FitWindow, barycentric, beta, blocks, diffusion, self_msd

    with h5py.File(traj, "r") as fh:
        t = fh["particles/all/position/time"][()]
    tr = read_h5md(traj, start=int(np.searchsorted(t, t[0] + skip_ps - 1e-9)))
    (name,) = list(tr.system.species)
    d = diffusion(tr, temperature_K, species=[name], n_blocks=BLOCKS)[f"D_{name}_m2_per_s"]
    com = barycentric(tr, tr.system.species[name])
    msds = [self_msd(com[b]) for b in blocks(len(tr), BLOCKS)]
    n = min(len(m) for m in msds)
    msd = np.mean([m[:n] for m in msds], axis=0)
    lags = np.arange(n) * float(tr.times_ps[1] - tr.times_ps[0])
    w = FitWindow()
    pick = np.unique(np.geomspace(max(1, w.start * n), w.stop * n, 6).astype(int))
    idx = np.concatenate([[0], pick])  # beta() drops the zero lag
    b = beta(lags[idx], msd[idx])
    return {"D_m2_per_s": d["mean"], "se": d["sem"], "beta": [float(x) for x in b],
            "beta_lags_ps": [float(x) for x in lags[pick]]}  # fmt: skip


def t_com(root: Path, traj: Path, skip_ps: float = SKIP_D_PS) -> dict | None:
    """Molecule-centre temperature (ADR 0020) by V-1's `com_temperature`, reported only (README §4). The trajectory
    holds the cores' velocities and the full atomic masses; a Drude particle moves with its core, so the molecules'
    momenta are right. None without velocities."""
    import importlib.util

    spec = importlib.util.spec_from_file_location("v1", root / "studies" / "2026-11-28_v1-viscosity-gk" / "analyze.py")
    v1 = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(v1)
    tc = v1.com_temperature(traj, skip_ps)
    if tc is None:
        return None
    return {"T_com_K": tc[0], "se_K": tc[1], "T0_minus_T_com_K": T_K - tc[0]}


def run(root: Path, gate: str) -> dict:
    out = {"gate": gate, "runs": {}, "problems": []}
    folder = root / "studies" / (STUDY + ("-lit" if gate == "arm-l" else ""))
    verdicts = []
    for system in ("emc_200", "dmc_200"):
        d = folder / "runs" / system / "T25C"
        th = read_thermo(d / "out" / "thermo.tsv")
        problems = health(th, LAST_STEP[gate])
        if gate == "arm-l":
            res = diffusion_and_beta(d / "out" / "trajectory.h5")
            res["t_com"] = t_com(root, d / "out" / "trajectory.h5")  # reported, not part of the verdict
            if not all(BETA[0] <= b <= BETA[1] for b in res["beta"]):
                problems.append(f"beta {min(res['beta']):.2f} to {max(res['beta']):.2f} leaves {BETA}")
            ref, tol = D[system]
            v = verdict(res["D_m2_per_s"], res["se"], ref, tol)
        else:
            package = root / "studies" / STUDY / "packages" / f"{system}.ucsys" / "system.json"
            rho, se = density(th, mass_amu(json.loads(package.read_text())))
            res = {"rho_g_cm3": rho, "se": se}
            ref, tol = RHO[system]
            v = verdict(rho, se, ref, tol)
        out["runs"][system] = {**res, "reference": ref, "tolerance": tol, "verdict": v, "problems": problems}
        out["problems"] += [f"{system}: {p}" for p in problems]
        verdicts.append(v)
    out["verdict"] = overall(verdicts, not out["problems"])
    return out


def main() -> int:
    if len(sys.argv) != 2 or sys.argv[1] not in LAST_STEP:
        print(__doc__, file=sys.stderr)
        return 2
    root = Path.cwd()
    out = run(root, sys.argv[1])
    path = root / "studies" / STUDY / "result" / f"gate_{sys.argv[1]}.json"
    path.parent.mkdir(exist_ok=True)
    path.write_text(json.dumps(out, indent=1) + "\n")
    print(json.dumps(out, indent=1))
    return {"pass": 0, "fail": 1}.get(out["verdict"], 3)


if __name__ == "__main__":
    sys.exit(main())
