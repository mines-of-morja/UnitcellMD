"""D of neat EMC per variant and the shares of README §4: python reading.py RUNS_DIR PROTOTYPE_DIR. Writes RUNS_DIR/result.json."""

import json
import sys
from pathlib import Path

import numpy as np

LAGS_PS = np.linspace(20, 100, 9).astype(int)


def diffusion(x: np.ndarray, frame_ps: float = 1.0) -> float:
    """D in 10⁻⁹ m²/s from molecule centres (frames, molecules, 3) in nm: slope of the MSD between 20 and 100 ps."""
    x = x - x.mean(axis=1, keepdims=True)
    lags = np.round(LAGS_PS / frame_ps).astype(int)
    msd = [((x[k:] - x[:-k]) ** 2).sum(axis=-1).mean() for k in lags]
    return float(np.polyfit(lags * frame_ps, msd, 1)[0] / 6 * 1000)


def with_error(x: np.ndarray, blocks: int = 5) -> tuple[float, float]:
    parts = [diffusion(b) for b in np.array_split(x, blocks)]
    return diffusion(x), float(np.std(parts, ddof=1) / np.sqrt(blocks))


def shares(d: dict[str, tuple[float, float]]) -> dict[str, tuple[float, float]]:
    """Each step's share of ln(D_R0/D_M1), with its error (independent runs)."""
    ln = {k: (np.log(v), e / v) for k, (v, e) in d.items()}
    total = ln["r0"][0] - ln["m1"][0]

    def share(end: str, start: str) -> tuple[float, float]:
        s = (ln[end][0] - ln[start][0]) / total
        return float(s), float(np.hypot(ln[end][1], ln[start][1]) / abs(total))

    out = {"lj": share("m1_lj", "m1"), "charges": share("q_r0", "m1_lj"), "polarization": share("r0", "q_r0")}
    out |= {"no_torsion": share("no_torsion", "m1")}
    if "drude_qm1" in d:
        out |= {"polarization_at_m1_charges": share("drude_qm1", "m1_lj"), "charges_with_drude": share("r0", "drude_qm1")}
    return out


if __name__ == "__main__":
    runs, prototype = Path(sys.argv[1]), Path(sys.argv[2])
    folders = {p.parent.name: p.parent for p in sorted(runs.glob("*/done"))} | {"r0": prototype}
    d, res = {}, {}
    for name, folder in folders.items():
        x = np.fromfile(folder / "centres.f64").reshape(-1, 200, 3)[500:]
        d[name] = with_error(x)
        t = np.loadtxt(folder / "temperatures.tsv")
        t = t[t[:, 0] > 500_000]
        res[name] = {"D_1e-9_m2_s": d[name], "ps": len(x), "centres_K": float(t[:, 1].mean()), "rotation_K": float(t[:, 2].mean())}
    out = {"runs": res, "shares_of_ln_D": shares(d) if {"m1", "m1_lj", "q_r0", "no_torsion"} <= set(d) else None}
    (runs / "result.json").write_text(json.dumps(out, indent=1) + "\n")
    print(json.dumps(out, indent=1))
