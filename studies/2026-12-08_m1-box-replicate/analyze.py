"""M1 box replicate: V-2's per-run analysis on the three new runs, compared with V-2 1x.

    ucmd-analysis/.venv/bin/python studies/2026-12-08_m1-box-replicate/analyze.py OUT.json \
        [--study STUDY_DIR] [--v2 docs/research/finite-size/v2.json]

The method is the one fixed in README.md before the runs: `../2026-11-28_box-size-1M/analyze.py`, unchanged. This file
only imports it and calls its `run_metrics` (first 0.5 ns skipped; barycentric self-MSD of the molecular centres of
mass; D = slope / 6 over the lags 0.5-2.5 ns) on each new run, and its `per_size` for the mean and the standard error
(SD / sqrt(n)) over the three runs. The criterion (README): for each species, the new mean agrees with V-2 1x's mean
within 2 combined standard errors, sqrt(SE_new^2 + SE_V2^2).

`--study` is the folder that holds `runs/` (default: this folder); the run data is local, never in git.
"""

from __future__ import annotations

import hashlib
import importlib.util
import json
import math
import os
import subprocess
import sys
from datetime import UTC, datetime
from pathlib import Path

os.environ.setdefault("HDF5_USE_FILE_LOCKING", "FALSE")

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
V2_SCRIPT = HERE.parent / "2026-11-28_box-size-1M" / "analyze.py"
V2_JSON = REPO / "docs" / "research" / "finite-size" / "v2.json"
SYSTEMS = ("m1_1x_s1", "m1_1x_s2", "m1_1x_s3")
CONDITION = "T20C"
SIZE = "1x"
CRITERION_SIGMA = 2.0  # README: agreement within 2 combined standard errors


def load_v2_module():
    spec = importlib.util.spec_from_file_location("v2_analyze", V2_SCRIPT)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def compare(new: dict, ref: dict, species, sigma: float = CRITERION_SIGMA) -> dict:
    """Per species: new - ref, the combined SE, z = difference / combined SE, agreement |z| <= sigma.
    `new` and `ref` are per_size rows ({"D_<n>": {"mean", "se"}})."""
    out = {}
    for n in species:
        a, b = new[f"D_{n}"], ref[f"D_{n}"]
        diff = a["mean"] - b["mean"]
        comb = math.sqrt(a["se"] ** 2 + b["se"] ** 2)
        z = diff / comb
        out[n] = {"new": a, "v2": b, "diff": diff, "diff_pct": 100.0 * diff / b["mean"], "combined_se": comb,
                  "z": z, "agrees": abs(z) <= sigma}  # fmt: skip
    return {"species": out, "sigma": sigma, "reproduced": all(v["agrees"] for v in out.values())}


def git_head(path: Path) -> str | None:
    try:
        return subprocess.run(["git", "-C", str(path), "rev-parse", "HEAD"], capture_output=True, text=True,
                              check=True).stdout.strip()  # fmt: skip
    except (OSError, subprocess.CalledProcessError):
        return None


def provenance(v2mod, study: Path) -> dict:
    import ucmd_analysis

    dirty = subprocess.run(["git", "-C", str(HERE), "status", "--porcelain", "--", str(HERE), str(V2_SCRIPT)],
                           check=False, capture_output=True, text=True).stdout.strip()  # fmt: skip
    return {
        "script": "studies/2026-12-08_m1-box-replicate/analyze.py",
        "script_git": git_head(HERE),
        "script_dirty": bool(dirty),
        "method": "studies/2026-11-28_box-size-1M/analyze.py (run_metrics, per_size), unchanged",
        "method_sha256": hashlib.sha256(V2_SCRIPT.read_bytes()).hexdigest(),
        "ucmd_analysis": str(getattr(ucmd_analysis, "__version__", "unknown")),
        "ucmd_analysis_git": git_head(Path(ucmd_analysis.__file__).parent),
        "python": sys.version.split()[0],
        "date": datetime.now(UTC).isoformat(timespec="seconds"),
        "study_dir": study.name,
        "windows_ps": {"fit": v2mod.WINDOW_PS, "check": v2mod.CHECK_PS, "drift": v2mod.HALF_WINDOW_PS,
                       "skip": v2mod.SKIP_PS},
    }


def main(out_path: str, study: Path, v2_json: Path) -> None:
    v2 = load_v2_module()
    runs = []
    for s in SYSTEMS:
        run = study / "runs" / s / CONDITION
        status = json.loads((run / "status.json").read_text())
        if status.get("state") != "done":
            raise SystemExit(f"{s}/{CONDITION} is not done: {status.get('state')}")
        r = v2.run_metrics(run / "out" / "trajectory.h5")
        r.update({"run": f"{study.name}/{s}", "size": SIZE, "seed": status.get("seed"), "engine": status.get("engine")})
        runs.append(r)
        print(f"{r['run']}: L {r['L_nm']:.4f} nm  " + "  ".join(f"D_{n} {r[f'D_{n}'] * 1e11:.2f}" for n in v2.SPECIES)
              + " e-11 m2/s", flush=True)  # fmt: skip
    rows = v2.per_size(runs)
    if list(rows) != [SIZE]:
        raise SystemExit(f"expected only {SIZE} runs, got sizes {list(rows)}")
    ref = json.loads(v2_json.read_text())
    if ref.get("preliminary"):
        raise SystemExit(f"{v2_json} is preliminary")
    cmp = compare(rows[SIZE], ref["per_size"][SIZE], v2.SPECIES)
    for n, v in cmp["species"].items():
        print(f"D_{n}: new {v['new']['mean'] * 1e11:.2f} +- {v['new']['se'] * 1e11:.2f}, V-2 "
              f"{v['v2']['mean'] * 1e11:.2f} +- {v['v2']['se'] * 1e11:.2f} e-11 m2/s; diff {v['diff_pct']:+.1f} %, "
              f"z = {v['z']:+.2f} -> {'agrees' if v['agrees'] else 'DISAGREES'}")  # fmt: skip
    print("V-2 reproduced" if cmp["reproduced"] else "V-2 NOT reproduced (finding about run-to-run spread)")
    result = {"provenance": provenance(v2, study), "runs": runs, "per_size": rows,
              "v2_reference": {"file": "docs/research/finite-size/v2.json", "row": ref["per_size"][SIZE],
                               "runs": [r["run"] for r in ref["runs"] if r.get("size") == SIZE]},
              "comparison": cmp}  # fmt: skip
    Path(out_path).write_text(json.dumps(result, indent=1, default=float) + "\n")


if __name__ == "__main__":
    args = sys.argv[1:]
    opts = {"--study": str(HERE), "--v2": str(V2_JSON)}
    pos = []
    while args:
        a = args.pop(0)
        if a in opts and args:
            opts[a] = args.pop(0)
        elif a.startswith("-"):
            raise SystemExit(__doc__)
        else:
            pos.append(a)
    if len(pos) != 1:
        raise SystemExit(__doc__)
    main(pos[0], Path(opts["--study"]).resolve(), Path(opts["--v2"]))
