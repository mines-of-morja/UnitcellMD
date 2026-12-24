"""t+ and the Onsager coefficients L_ij of M1 from the seven NVT runs of V-2 (method, checks, readings: README.md).

    bash studies/2026-12-24_m1-tplus-v2/run.sh          # the job: reads every input fully, then runs this file
    ... tplus.py --inputs                               # only the seven trajectory files, one per line
    ... tplus.py [--out FILE] [--reference v2.json]     # default FILE: result/tplus.json; refuses an existing one

The run list, the skip, the temperature, the block count and the jackknife are V-2's own (its analyze.py is imported),
so the two analyses cannot drift apart. The estimator is `ucmd_analysis.transport.transport`, which forms the same
kappa as V-2's `kappa_blocks` but keeps the L_ij. kappa and the ions' D must come out as in v2.json, or nothing is
written.

Exit: 0 written; 1 a check failed or an input is unreadable; 2 not started (an input is missing, a result exists).
"""

from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import os
import statistics as st
import subprocess
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).absolute().parent  # not resolve(): a study folder may be a link to the Linux disk
STUDIES = HERE.parent
REPO = STUDIES.parent
sys.path.insert(0, str(REPO / "ucmd-analysis/src"))
import ucmd_analysis
from ucmd_analysis import constants as c
from ucmd_analysis.io import read_h5md
from ucmd_analysis.salt_diffusion import solvent_frame_l
from ucmd_analysis.transport import FitWindow, transport

V2_SCRIPT = STUDIES / "2026-11-28_box-size-1M/analyze.py"
V2_RESULT = REPO / "docs/research/finite-size/v2.json"
OUTLIER = "2026-11-28_box-size-1M-nvt1x/m1_1x_s3"  # kappa 0.099 S/m in v2.json, known before this study
# our key: V-2's key. kappa does not change if the two ions are swapped, t+ does; the ions' D catch that.
SAME_AS_V2 = {"kappa_S_per_m": "kappa", "kappa_NE_S_per_m": "kappa_NE_blocks",
              "D_Li_m2_per_s": "D_Li_blocks", "D_PF6_m2_per_s": "D_PF6_blocks"}  # fmt: skip
REL_TOL = 1e-6  # README, "Checks": the first frame shifted by one moves kappa by 3e-3
FRAME_TOL = 1e-9  # ADR 0013, decision 5
WINDOW = FitWindow(0.1, 0.5)  # of a block's lags; V-2's kappa_blocks takes the library's default, which is this
L_KEYS = ("L_pp", "L_mm", "L_pm")
RUN_KEYS = ("kappa_S_per_m", "kappa_NE_S_per_m", "t_plus_COM", "t_plus_SOL")


def load_v2():
    spec = importlib.util.spec_from_file_location("v2_analyze", V2_SCRIPT)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


v2 = load_v2()


# -- inputs -----------------------------------------------------------------------------------------------------------


def run_list() -> list[tuple[str, str]]:
    """(run, size) of V-2's plan, e.g. ("2026-11-28_box-size-1M-nvt1x/m1_1x_s1", "1x")."""
    return [(f"{study}/{system}", size) for size, (study, systems) in v2.NVT.items() for system in systems]


def find_trajectory(run: str) -> Path:
    """The run's file in $UCMD_STUDIES (default: the studies/ folder of this checkout), else in the run folder on the
    Linux disk ($UCMD_RUNS_DIR or $UCMD_RUNS, default ~/ucmd-runs), where runs_on_ext4.sh moves studies."""
    study, system = run.split("/")
    studies = os.environ.get("UCMD_STUDIES") or STUDIES
    runs = os.environ.get("UCMD_RUNS_DIR") or os.environ.get("UCMD_RUNS") or Path.home() / "ucmd-runs"
    tried = [Path(root) / study / "runs" / system / "T20C/out/trajectory.h5" for root in (studies, runs)]
    for path in tried:
        if path.is_file():
            return path
    print(f"{run}: no trajectory; looked for", *tried, sep="\n  ", file=sys.stderr)
    raise SystemExit(2)


def first_frame(path: Path) -> int:
    """V-2's rule (`barycentric_coms`): the first frame at or after the skip, with 1e-6 ps of slack. The slack matters:
    the time axis is a running sum of 1 fs steps, and ceil(skip / frame interval) starts one frame later."""
    import h5py

    with h5py.File(path, "r") as fh:
        t = np.asarray(fh["particles/all/position/time"][()], dtype=np.float64)
    return int(np.searchsorted(t, t[0] + v2.SKIP_PS - 1e-6))


def commit_of(path: Path) -> str | None:
    """HEAD of the git repository that tracks `path`, with "-dirty" if its folder differs; None if none tracks it."""

    def git(*args: str) -> str:
        return subprocess.run(["git", "-C", str(path.parent), *args], capture_output=True, text=True, check=True).stdout

    try:
        git("ls-files", "--error-unmatch", path.name)
        return git("rev-parse", "HEAD").strip() + ("-dirty" if git("status", "--porcelain", "-uno", ".") else "")
    except (OSError, subprocess.CalledProcessError):
        return None


# -- one run ----------------------------------------------------------------------------------------------------------


def t_plus(lpp: float, lmm: float, lpm: float) -> float:
    return (lpp - lpm) / (lpp + lmm - 2 * lpm)


def measure(path: Path) -> dict:
    """`transport` on one run with V-2's settings, and what the result file says about the run."""
    with path.open("rb") as fh:
        sha = hashlib.file_digest(fh, "sha256").hexdigest()
    traj = read_h5md(path, start=first_frame(path))
    out = transport(traj, v2.T_K, v2.CATION, v2.ANION, n_blocks=v2.BLOCKS, window=WINDOW, charges="formal",
                    keep_blocks=True)  # fmt: skip
    frames = out["_meta"]["frames"]  # `transport` puts the reference frames here, in place of the frame count
    if "omega_0" not in frames:
        raise SystemExit(f"{path}: no solvent frame: {frames.get('not_reported')}")
    return {"transport": out, "sha256": sha, "n_atoms": traj.system.n_atoms,
            "analysed_ps": float(traj.times_ps[-1] - traj.times_ps[0]), "c_mol_per_L": frames["c_e_mol_per_L"],
            "omega_minus": frames["omega_minus"], "omega_0": frames["omega_0"]}  # fmt: skip


def differences_from_v2(run: str, out: dict, ref: dict) -> list[str]:
    """One line per quantity that does not reproduce v2.json. Written so that a NaN fails."""
    return [f"{run}: {ours} = {out[ours]['mean']!r}, v2.json {theirs} = {ref[theirs]!r}"
            for ours, theirs in SAME_AS_V2.items()
            if not abs(out[ours]["mean"] - ref[theirs]) <= REL_TOL * abs(ref[theirs])]  # fmt: skip


def frame_error(m: dict) -> float:
    """Largest |t+_SOL from the transformed L - the library's t+_SOL from solvent-frame displacements|, over blocks."""
    b = m["transport"]["_blocks"]
    own = [t_plus(*to_sol(m["omega_minus"], m["omega_0"], *lij)) for lij in zip(*(b[k] for k in L_KEYS), strict=True)]
    return max(abs(x - y) for x, y in zip(own, b["t_plus_SOL"], strict=True))


def to_sol(omega_minus: float, omega_0: float, lpp: float, lmm: float, lpm: float) -> tuple[float, float, float]:
    return solvent_frame_l(lpp, lmm, lpm, 1.0 - omega_minus - omega_0, omega_minus, omega_0)


# -- across runs ------------------------------------------------------------------------------------------------------


def pooled_estimates(rows: list[dict], omega_minus: float, omega_0: float) -> dict[str, float]:
    """Ratio of means: the L_ij are averaged over the runs first, unweighted; every other number follows from them."""
    com = [st.fmean(r[f"{k}_COM"]["mean"] for r in rows) for k in L_KEYS]
    sol = to_sol(omega_minus, omega_0, *com)
    e2 = c.ELEMENTARY_CHARGE_C**2
    return {
        **{f"{k}_COM": x for k, x in zip(L_KEYS, com, strict=True)},
        **{f"{k}_SOL": x for k, x in zip(L_KEYS, sol, strict=True)},
        "kappa_S_per_m": e2 * (com[0] + com[1] - 2 * com[2]),
        "kappa_NE_S_per_m": st.fmean(r["kappa_NE_S_per_m"]["mean"] for r in rows),
        "sigma_plus_SOL_S_per_m": e2 * (sol[0] - sol[2]),
        "sigma_minus_SOL_S_per_m": e2 * (sol[1] - sol[2]),
        "t_plus_COM": t_plus(*com),
        "t_plus_SOL": t_plus(*sol),
    }


def mean_of_ratios(rows: list[dict], omega_minus: float, omega_0: float) -> dict[str, float]:
    """The variant: t+ of every run from that run's own L_ij, then the mean over runs."""
    return {"t_plus_SOL": st.fmean(pooled_estimates([r], omega_minus, omega_0)["t_plus_SOL"] for r in rows)}


def with_se(rows: list[dict], estimator, omega_minus: float, omega_0: float) -> dict[str, dict[str, float]]:
    """{"value", "se"}, the SE by V-2's jackknife over runs. For a plain mean that is SD / sqrt(n)."""
    value, se = v2.jackknife(rows, lambda rs: estimator(rs, omega_minus, omega_0))
    return {k: {"value": value[k], "se": se[k]} for k in value}


def build_result(rows: list[dict], c_mol_per_l: float, omega_minus: float, omega_0: float) -> dict:
    def pool(rs: list[dict], estimator=pooled_estimates) -> dict:
        return with_se(rs, estimator, omega_minus, omega_0)

    without = pool([r for r in rows if r["run"] != OUTLIER])
    by_size = {}
    for size in v2.NVT:
        rs = [r for r in rows if r["size"] == size]
        by_size[size] = {"t_plus_SOL": pool(rs)["t_plus_SOL"], "n_runs": len(rs)}
    return {
        "study": "2026-12-24_m1-tplus-v2", "model": "M1", "system": "LiPF6 in EC:EMC 3:7 w:w", "T_K": v2.T_K,
        "c_mol_per_L": c_mol_per_l,
        "estimator": {"skip_ps": v2.SKIP_PS, "blocks": v2.BLOCKS, "fit_window_fraction": [WINDOW.start, WINDOW.stop],
                      "charges": "formal", "pooling": "ratio of means over runs, jackknife over runs"},
        "provenance": {"ucmd_analysis_version": ucmd_analysis.__version__,
                       "ucmd_analysis_commit": commit_of(Path(ucmd_analysis.__file__)),
                       "umbrella_commit": commit_of(Path(__file__).absolute())},
        "omega_minus": omega_minus, "omega_0": omega_0,
        "runs": rows,
        "pooled": {**pool(rows), "n_runs": len(rows)},
        "variants": {"mean_of_ratios": pool(rows, mean_of_ratios),
                     "without_m1_1x_s3": {k: without[k] for k in ("t_plus_SOL", "kappa_S_per_m")}},
        "by_size": by_size,
    }  # fmt: skip


def analyse(reference: Path) -> dict:
    ref = {r["run"]: r for r in json.loads(reference.read_text())["runs"]}
    inputs = [(run, size, find_trajectory(run)) for run, size in run_list()]
    rows, measured, failed = [], [], []
    for run, size, path in inputs:
        try:
            m = measure(path)
        except OSError as exc:
            raise SystemExit(f"{path}: cannot be read: {exc}") from exc
        out = m["transport"]
        failed += differences_from_v2(run, out, ref[run])
        if not (err := frame_error(m)) <= FRAME_TOL:
            failed.append(f"{run}: t+_SOL from the transformed L is off by {err:.1e}")
        rows.append({"run": run, "size": size, "n_atoms": m["n_atoms"], "analysed_ps": m["analysed_ps"],
                     "trajectory_sha256": m["sha256"], "kappa_v2_S_per_m": ref[run]["kappa"],
                     **{f"{k}_COM": out[k] for k in L_KEYS}, **{k: out[k] for k in RUN_KEYS}})  # fmt: skip
        measured.append(m)
        rel = out["kappa_S_per_m"]["mean"] / ref[run]["kappa"] - 1
        print(f"{run}: kappa {out['kappa_S_per_m']['mean']:.4f} S/m ({rel:+.1e} from v2.json), frames agree to "
              f"{err:.1e}", flush=True)  # fmt: skip
    for key in ("omega_minus", "omega_0"):  # one composition at every size, so one set of mass fractions
        if np.ptp([m[key] for m in measured]) > 1e-9:
            failed.append(f"{key} differs between the runs: not the same composition")
    if failed:
        raise SystemExit("checks failed, no result written:\n  " + "\n  ".join(failed))
    return build_result(rows, st.fmean(m["c_mol_per_L"] for m in measured), measured[0]["omega_minus"],
                        measured[0]["omega_0"])  # fmt: skip


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--inputs", action="store_true", help="only print the seven trajectory files")
    parser.add_argument("--out", type=Path, default=HERE / "result/tplus.json")
    parser.add_argument("--reference", type=Path, default=V2_RESULT, help="V-2's result file")
    args = parser.parse_args()
    if args.out.exists():
        print(f"{args.out} exists; move it away first, or give another --out", file=sys.stderr)
        raise SystemExit(2)
    if args.inputs:
        print(*(find_trajectory(run) for run, _ in run_list()), sep="\n")
        return
    result = analyse(args.reference)
    text = json.dumps(result, indent=1, allow_nan=False) + "\n"
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("x") as fh:  # "x": never over a file that appeared meanwhile
        fh.write(text)
    p = result["pooled"]
    print(*(f"{k} = {p[k]['value']:.4g} +- {p[k]['se']:.2g}" for k in p if k != "n_runs"), args.out, sep="\n")


if __name__ == "__main__":
    main()
