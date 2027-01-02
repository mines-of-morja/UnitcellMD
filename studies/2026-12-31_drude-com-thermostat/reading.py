"""Apply README §4 to a finished run: python reading.py OUT_DIR [--skip-ps 500]. Writes OUT_DIR/result.json."""

import argparse
import json
from pathlib import Path

import numpy as np
from motion import block_mean  # ../2026-12-30_r0-emc-thermostat-test


def verdict(offset: float, se: float, drift: float) -> str:
    """The limits of README §4; `offset` is centres minus target, K; `drift` in kJ/mol/ps for the box."""
    if abs(drift) > 3.5:
        return "failed: the conserved energy drifts more than in arm L"
    if abs(offset) <= max(1.0, 2 * se):
        return "passed: the centres are at the target"
    return "failed: the centres are not at the target"


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("out", type=Path)
    ap.add_argument("--skip-ps", type=float, default=500.0)
    a = ap.parse_args()
    info = json.loads((a.out / "run.json").read_text())
    names = (a.out / "temperatures.tsv").read_text().splitlines()[0].lstrip("# ").split("\t")
    d = np.loadtxt(a.out / "temperatures.tsv", ndmin=2)
    d = d[d[:, 0] * info["dt_ps"] > a.skip_ps]
    blocks = min(10, len(d))
    res = {"run": info, "last_ps": float(d[-1, 0] * info["dt_ps"])}
    for k, name in enumerate(names[1:], start=1):
        if name != "conserved_kjmol":
            res[name] = dict(zip(("mean", "se"), block_mean(d[:, k], blocks), strict=True))
    res["potential_kjmol_per_molecule"] = {k: v / info["molecules"] for k, v in res["potential_kjmol"].items()}
    res["drift_kjmol_ps"] = float(np.polyfit(d[:, 0] * info["dt_ps"], d[:, names.index("conserved_kjmol")], 1)[0])
    off = {k: res[f"{k}_K"]["mean"] - info["target_K"] for k in ("centres", "rotation", "internal")}
    res |= {"minus_target_K": off, "verdict": verdict(off["centres"], res["centres_K"]["se"], res["drift_kjmol_ps"])}
    (a.out / "result.json").write_text(json.dumps(res, indent=1) + "\n")
    print(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
