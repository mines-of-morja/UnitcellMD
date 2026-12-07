"""Trial T3 (docs/research/trials/T3-density-protocol.md): analysis and the pre-registered decision.

Run from the workspace root with the ucmd-analysis venv, after the three arm (b) runs are done (from another
checkout, set UCMD_WORKSPACE to the workspace that holds the runs):

    HDF5_USE_FILE_LOCKING=FALSE ucmd-analysis/.venv/bin/python \\
        docs/research/trials/T3/t3_analyze.py docs/research/trials/T3/t3_result.json

Amendment 2 of the plan fixes what is computed here, before any arm (b) run:

- Arm (a): the three V-2 1x NVT runs at the model's NPT volume (studies/2026-11-28_box-size-1M-nvt1x).
  Arm (b): the same three packings, their last frame rescaled to 1.1817 g/cm³ (Landesfeind 2019
  printed fit, 1 M, 20 °C), NVT 10 ns under the same protocol (studies/2026-12-07_t3-density-nvt).
- Per run, V-2's estimator unchanged (studies/2026-11-28_box-size-1M/analyze.py `run_metrics`):
  0.5 ns skipped, D of Li⁺, PF₆⁻, EC, EMC from the barycentric self-MSD over lags 0.5-2.5 ns.
  Also: mean pressure and density over the analysed part, and the first-shell contacts per Li⁺
  (EC and EMC carbonyl O, PF₆⁻ P) within 0.28 nm (`ucmd-analyze shell`, as T2).
- Per arm: mean ± SE over the three runs. Per species: Δ = D(b) − D(a) and its combined SE.
- Rule 1 ("does not matter") if no species changes by more than 2 combined SE; rule 2 if any
  does. Transport is reported, never used to choose a model; this rule only decides whether
  the density error matters for D at our precision.
"""

from __future__ import annotations

import importlib.util
import json
import math
import os
import statistics as st
import subprocess
import sys
from pathlib import Path

import numpy as np

CODE = Path(__file__).resolve().parents[4]  # this checkout: tools/study
# the workspace with the run data and ucmd-analysis (a worktree has neither): UCMD_WORKSPACE, default this checkout
ROOT = Path(os.environ.get("UCMD_WORKSPACE", CODE)).resolve()
STUDIES = ROOT / "studies"
ARMS = {
    "a": ("2026-11-28_box-size-1M-nvt1x", ("m1_1x_s1", "m1_1x_s2", "m1_1x_s3")),
    "b": ("2026-12-07_t3-density-nvt", ("m1_1x_s1_rho", "m1_1x_s2_rho", "m1_1x_s3_rho")),
}
SPECIES = ("Li", "PF6", "EC", "EMC")
RHO_EXP = 1.1817  # g/cm³, Landesfeind 2019 Eq. S1 printed, 1 M, 20 °C (research/landesfeind-density)
SKIP_PS = 500.0
SHELL_NM = 0.28
PARTNERS = ["EC:O:1", "EMC:O:1", "PF6:P"]
SIGMAS = 2.0


def v2_module():
    path = STUDIES / "2026-11-28_box-size-1M/analyze.py"
    spec = importlib.util.spec_from_file_location("v2_analyze", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def mean_se(xs: list[float]) -> dict:
    return {"mean": st.fmean(xs), "se": st.stdev(xs) / math.sqrt(len(xs)) if len(xs) > 1 else math.nan,
            "n": len(xs)}


def compare(a: dict, b: dict) -> dict:
    """Δ = b − a, the combined SE, and Δ in combined SE."""
    delta = b["mean"] - a["mean"]
    se = math.hypot(a["se"], b["se"])
    return {"delta": delta, "delta_rel_pct": 100.0 * delta / a["mean"], "combined_se": se,
            "sigmas": delta / se if se > 0 else math.inf, "resolved": abs(delta) > SIGMAS * se}


def decide(species: dict) -> dict:
    changed = [n for n, c in species.items() if c["resolved"]]
    if changed:
        return {"rule": 2, "changed": changed,
                "reading": "the density error matters for D: a force-field defect, fixed on the fit side (M2); "
                           "production stays NPT; the NVT results are a sensitivity bound"}
    return {"rule": 1, "changed": [],
            "reading": "the density error does not matter for D at our precision; production stays NPT"}


def thermo_means(run: Path) -> dict:
    with (run / "out/thermo.tsv").open() as fh:
        names = fh.readline().lstrip("# ").strip().split("\t")
        rows = np.loadtxt(fh)
    t = rows[:, names.index("time_ps")]
    keep = t >= t[0] + SKIP_PS
    p = rows[keep, names.index("pressure_bar")]
    return {"pressure_bar": float(p.mean()), "temperature_K": float(rows[keep, names.index("temperature_K")].mean())}


def shell(traj: Path) -> dict:
    cmd = [str(ROOT / "ucmd-analysis/.venv/bin/ucmd-analyze"), "shell", str(traj), "--skip-ps", str(SKIP_PS),
           "--a", "Li:Li"]
    for b in PARTNERS:
        cmd += ["--b", b]
    for _ in PARTNERS:
        cmd += ["--r-cut-nm", str(SHELL_NM)]
    return json.loads(subprocess.run(cmd, capture_output=True, text=True, check=True).stdout)["mean_contacts"]


def density(traj: Path, volume_nm3: float) -> float:
    import h5py

    sys.path.insert(0, str(CODE / "tools/study"))
    from package_from_run import total_mass_amu, volume_at_density_nm3

    with h5py.File(traj, "r") as fh:
        raw = fh["parameters/ucmd/system_json"][()]
    mass = total_mass_amu(json.loads(raw.decode() if isinstance(raw, bytes) else str(raw)))
    return volume_at_density_nm3(mass, 1.0) / volume_nm3


def main(out: Path) -> None:
    v2 = v2_module()
    runs: dict[str, list[dict]] = {}
    for arm, (study, systems) in ARMS.items():
        runs[arm] = []
        for s in systems:
            run = STUDIES / study / "runs" / s / "T20C"
            if json.loads((run / "status.json").read_text()).get("state") != "done":
                raise SystemExit(f"{run}: not done")
            traj = run / "out/trajectory.h5"
            r = v2.run_metrics(traj)
            r.update(thermo_means(run))
            r["density_g_cm3"] = density(traj, r["volume_nm3"])
            r["shell_0p28"] = shell(traj)
            r["run"] = f"{study}/{s}"
            runs[arm].append(r)
            print(f"{arm} {s}: rho {r['density_g_cm3']:.4f}  p {r['pressure_bar']:.0f} bar  "
                  + "  ".join(f"D_{n} {r[f'D_{n}'] * 1e11:.2f}" for n in SPECIES), flush=True)
    arms = {arm: {key: mean_se([r[key] for r in rs])
                  for key in [f"D_{n}" for n in SPECIES] + ["pressure_bar", "density_g_cm3", "temperature_K"]}
            for arm, rs in runs.items()}
    for arm, rs in runs.items():
        for partner in rs[0]["shell_0p28"]:
            arms[arm][f"shell_{partner}"] = mean_se([r["shell_0p28"][partner] for r in rs])
    species = {n: compare(arms["a"][f"D_{n}"], arms["b"][f"D_{n}"]) for n in SPECIES}
    result = {"trial": "T3", "plan": "docs/research/trials/T3-density-protocol.md (Amendment 2)",
              "rho_exp_g_cm3": RHO_EXP, "skip_ps": SKIP_PS, "fit_window_ps": list(v2.WINDOW_PS),
              "shell_cutoff_nm": SHELL_NM, "runs": runs, "arms": arms, "species": species,
              "decision": decide(species)}
    out.write_text(json.dumps(result, indent=1) + "\n")
    print(json.dumps(result["decision"]), file=sys.stderr)


if __name__ == "__main__":
    main(Path(sys.argv[1]))
