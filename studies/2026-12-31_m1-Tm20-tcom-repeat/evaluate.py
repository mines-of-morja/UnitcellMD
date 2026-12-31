"""T_com of M1 at -20 °C, three repeats of the failed check: the reading fixed in README.md.

    HDF5_USE_FILE_LOCKING=FALSE ucmd-analysis/.venv/bin/python \
        <checkout>/studies/2026-12-31_m1-Tm20-tcom-repeat/evaluate.py [--data DIR] [--out result.json]

Reads runs/s<seed>/tcom.json (written by run.sh) and the provenance in each trajectory. The verdict is ADR 0020's
rule, |T_com - T0| <= max(2 SE, 0.5 K), on the mean of the three new runs. The first check is reported next to it and
never enters the verdict. No verdict before all three runs are there. Exit 0 with a verdict, 1 without.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
SEEDS = (20261401, 20261402, 20261403)
T0 = 253.15  # K
FLOOR = 0.5  # K, ADR 0020 item 2
# what the first check's trajectory recorded (job ecbc, 2026-12-23)
EXPECTED = {
    "engine_git_hash": "d4aefdc54f25",
    "system_sha256": "3f5d02a5c53deea74a4f5f6aac58a56ef11aa2a09a044d1b102fed02b6db6aec",
    "image_id": "sha256:b03b4b352e6d91f1a3afbedc05d32af19e81ee00f227c796e9c34b8ebb34be0b",
    "openmm_version": "8.5",
    "platform": "HIP",
    "precision": "mixed",
    # sha256 of the first stored frame's positions. Until 2026-12-31 this line compared reference_energy_kjmol, which cannot
    # agree: the engine takes it at positions displaced at random with the run's own seed (ucmd-cli, STREAM_CONFORMANCE).
    "start_positions_sha256": "e080a432b9c1ecdcec7af754cfcfa266247d1ce3d90e0d8bc47874f919d86a10",
}


def rule(t_com: float, se: float) -> dict:
    """ADR 0020: T_com must be T0 within 2 SE or 0.5 K."""
    allowed = max(2 * se, FLOOR)
    dev = t_com - T0
    return {"T_com_K": t_com, "se_K": se, "deviation_K": dev, "allowed_K": allowed, "pass": abs(dev) <= allowed}


def mean(runs: list[dict]) -> tuple[float, float, float]:
    """Mean of runs of equal length, its SE from the runs' block errors, and its SE from their scatter."""
    n = len(runs)
    t = [r["T_com_K"] for r in runs]
    m = sum(t) / n
    blocks = math.sqrt(sum(r["T_com_stderr_K"] ** 2 for r in runs)) / n
    scatter = math.sqrt(sum((x - m) ** 2 for x in t) / (n - 1) / n)
    return m, blocks, scatter


def reading(new: list[dict], first: dict) -> dict:
    m, blocks, scatter = mean(new)
    m4, blocks4, scatter4 = mean([*new, first])
    verdict = rule(m, blocks)
    if verdict["pass"]:
        outcome = "A: the target is confirmed"
    elif verdict["deviation_K"] < 0:
        outcome = "B: the liquid is too cold at this target"
    else:
        outcome = "C: the liquid is too warm at this target"
    return {
        "T0_K": T0,
        "verdict_three_new": verdict,
        "outcome": outcome,
        "three_new_with_scatter_error": rule(m, scatter),
        "all_four_reported_only": rule(m4, blocks4) | {"se_from_scatter_K": scatter4},
        "single_runs": [rule(r["T_com_K"], r["T_com_stderr_K"]) | {"T_onstep_K": r["T_onstep_K"]} for r in new],
        "first_check": rule(first["T_com_K"], first["T_com_stderr_K"]),
    }


def provenance(path: Path) -> dict:
    import h5py

    with h5py.File(path, "r") as f:
        attrs = {**f["parameters/ucmd"].attrs, **f["parameters/ucmd/backend"].attrs}
        attrs["start_positions_sha256"] = hashlib.sha256(f["particles/all/position/value"][0].tobytes()).hexdigest()
    return {k: v.decode() if isinstance(v, bytes) else str(v) for k, v in attrs.items() if k in EXPECTED}


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--data", type=Path, default=Path.home() / "ucmd-runs/2026-12-31_m1-Tm20-tcom-repeat")
    ap.add_argument("--out", type=Path, default=HERE / "result" / "result.json")
    args = ap.parse_args()
    new, missing = [], []
    for seed in SEEDS:
        d = args.data / f"runs/s{seed}"
        if not (d / "tcom.json").is_file() or not (d / "tcom.json").stat().st_size:
            missing.append(seed)
            continue
        seen = provenance(d / "out/trajectory.h5")
        wrong = {k: seen.get(k) for k, v in EXPECTED.items() if seen.get(k) != v}
        if wrong:
            sys.exit(f"seed {seed} ran with something else than the first check: {wrong}")
        new.append(json.loads((d / "tcom.json").read_text()) | {"seed": seed})
    if missing:
        sys.exit(f"no verdict yet: no result for seed {missing}")
    result = reading(new, json.loads((HERE / "first_check_tcom.json").read_text())) | {"seeds": list(SEEDS)}
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(result, indent=1) + "\n")
    print(json.dumps(result, indent=1))


if __name__ == "__main__":
    main()
