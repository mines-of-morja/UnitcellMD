"""The criterion of this study's README: MSD and β = d ln MSD / d ln t of Li⁺ and PF₆⁻, D and κ_NE at T₀.

    ucmd-analysis/.venv/bin/python analyze_msd.py TRAJECTORY.h5 --out msd_beta.json

README (fixed before the run): "D and κ_NE at −20 °C count as values, not limits, only if β ≥ 0.95 for both ions
over a fit window of at least a factor 3 in lag, with lags up to 30 ns at most. Otherwise the lower D is reported
as a tighter upper limit."

How the sentence is applied (nothing else is chosen here):
- MSD of the molecules' centres of mass in the barycentric frame, averaged over all time origins of the whole run
  after the skip (500 ps, as the 20 ns runs of 2026-12-13_gruber-vc-nvt-Tscan-M1 that this run continues).
- β(t) on lags spaced evenly in ln t (POINTS_PER_DECADE per decade, from one frame to the largest lag), by
  `ucmd_analysis.transport.beta`, the same function the C0 gate uses.
- A window [t₁, t₂] passes if t₂ ≥ 3 t₁, t₂ ≤ 30 ns and β ≥ 0.95 at every grid lag in it, for Li⁺ and PF₆⁻ alike.
  Among passing windows the widest is reported, then the one at the larger lags.
- D: least-squares slope of the MSD over the lags in the window, / 6. κ_NE = e²/(V k_B T₀) Σ N_i z_i² D_i with
  the formal charges. The two halves of the run give the same quantities as a consistency check (no block error:
  a 30 ns lag does not fit into five blocks).
- No passing window: the "lower D" is the D over the last factor-3 window [10, 30] ns, reported as an upper limit
  (in a subdiffusive MSD the slope falls with the lag, so it is the lowest of the factor-3 windows).
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np

T0_K = 253.15  # README: T₀ = 253.15 K (ADR 0020: transport always at T₀)
SKIP_PS = 500.0
MAX_LAG_PS = 30_000.0  # README: lags up to 30 ns at most
FACTOR = 3.0  # README: a fit window of at least a factor 3 in lag
BETA_MIN = 0.95  # README
POINTS_PER_DECADE = 10
IONS = ("Li", "PF6")


def lag_grid(n_lags: int, points_per_decade: int = POINTS_PER_DECADE) -> np.ndarray:
    """Indices 1..n_lags-1 spaced evenly in ln t (duplicates removed)."""
    decades = np.log10(n_lags - 1)
    k = np.unique(np.round(np.logspace(0, decades, int(decades * points_per_decade) + 1)).astype(int))
    return k[(k >= 1) & (k < n_lags)]


def beta_on_grid(lags_ps: np.ndarray, msd: np.ndarray, idx: np.ndarray) -> np.ndarray:
    """β at the grid lags idx (d ln MSD / d ln t by central differences on the grid)."""
    from ucmd_analysis.transport import beta

    sel = np.concatenate([[0], idx])  # beta() drops the first (zero) lag
    return beta(lags_ps[sel], msd[sel])


def windows(t_ps: np.ndarray, betas: dict[str, np.ndarray], *, factor: float = FACTOR,
            beta_min: float = BETA_MIN, max_lag_ps: float = MAX_LAG_PS) -> list[tuple[float, float]]:  # fmt: skip
    """Maximal windows [t_i, t_j] of consecutive grid lags with β ≥ beta_min for every series, t_j ≤ max_lag_ps
    and t_j / t_i ≥ factor; sorted widest first, then by larger lags."""
    ok = np.all([b >= beta_min for b in betas.values()], axis=0) & (t_ps <= max_lag_ps + 1e-9)
    out, i = [], 0
    while i < len(t_ps):
        if not ok[i]:
            i += 1
            continue
        j = i
        while j + 1 < len(t_ps) and ok[j + 1]:
            j += 1
        if t_ps[j] / t_ps[i] >= factor - 1e-9:
            out.append((float(t_ps[i]), float(t_ps[j])))
        i = j + 1
    return sorted(out, key=lambda w: (-np.log(w[1] / w[0]), -w[1]))


def beta_factor3(t_ps: np.ndarray, msd_grid: np.ndarray) -> list[list[float]]:
    """[t₁, t₂, β] with β = ln(MSD₂/MSD₁) / ln(t₂/t₁) for each grid lag t₁ and the first grid lag t₂ ≥ 3 t₁
    (up to 30 ns): the endpoint form of β over each factor-3 window, reported beside the criterion."""
    out = []
    for i in range(len(t_ps)):
        j = int(np.searchsorted(t_ps, FACTOR * t_ps[i] - 1e-9))
        if j < len(t_ps) and t_ps[j] <= MAX_LAG_PS + 1e-9:
            b = np.log(msd_grid[j] / msd_grid[i]) / np.log(t_ps[j] / t_ps[i])
            out.append([float(t_ps[i]), float(t_ps[j]), float(b)])
    return out


def d_in_window(lags_ps: np.ndarray, msd_nm2: np.ndarray, window: tuple[float, float]) -> float:
    """D in m²/s from the least-squares slope of the MSD over the lags in the window."""
    from ucmd_analysis import constants as c

    sel = (lags_ps >= window[0] - 1e-9) & (lags_ps <= window[1] + 1e-9)
    if sel.sum() < 3:
        raise ValueError(f"fewer than 3 lags in {window} ps")
    return float(np.polyfit(lags_ps[sel], msd_nm2[sel], 1)[0]) / 6.0 * c.NM2_PER_PS_IN_M2_PER_S


def kappa_ne(d: dict[str, float], counts: dict[str, int], charges: dict[str, float], volume_nm3: float,
             temperature_K: float) -> float:  # fmt: skip
    """Nernst–Einstein conductivity in S/m."""
    from ucmd_analysis import constants as c

    kt = c.BOLTZMANN_J_PER_K * temperature_K
    v = volume_nm3 * c.NM_IN_M**3
    return c.ELEMENTARY_CHARGE_C**2 / (v * kt) * sum(counts[n] * charges[n] ** 2 * d[n] for n in d)


def evaluate(lags_ps: np.ndarray, msd: dict[str, np.ndarray], counts: dict[str, int], charges: dict[str, float],
             volume_nm3: float, temperature_K: float) -> dict:  # fmt: skip
    """The README's verdict for one set of MSDs (the whole run or a half)."""
    idx = lag_grid(len(lags_ps))
    t = lags_ps[idx]
    betas = {n: beta_on_grid(lags_ps, m, idx) for n, m in msd.items()}
    passing = windows(t, betas)
    last = (MAX_LAG_PS / FACTOR, MAX_LAG_PS)
    if lags_ps[-1] < last[1]:
        raise ValueError(f"the run gives lags up to {lags_ps[-1]:.0f} ps, the README's window needs {last[1]:.0f}")
    window = passing[0] if passing else last
    d = {n: d_in_window(lags_ps, m, window) for n, m in msd.items()}
    k = kappa_ne(d, counts, charges, volume_nm3, temperature_K)
    return {
        "verdict": "values" if passing else "upper limits",
        "window_ps": list(window),
        "passing_windows_ps": [list(w) for w in passing],
        "D_m2_per_s": d,
        "kappa_NE_S_per_m": k,
        "kappa_NE_mS_per_cm": k * _s_per_m_in_ms_per_cm(),
        "beta_grid": {"lag_ps": [float(x) for x in t], **{n: [float(x) for x in b] for n, b in betas.items()}},
        "beta_factor3": {n: beta_factor3(t, m[idx]) for n, m in msd.items()},
    }


def _s_per_m_in_ms_per_cm() -> float:
    from ucmd_analysis import constants as c

    return c.S_PER_M_IN_MS_PER_CM


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("trajectory", type=Path)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--temperature-K", type=float, default=T0_K)
    ap.add_argument("--skip-ps", type=float, default=SKIP_PS)
    a = ap.parse_args(argv)

    import h5py
    from ucmd_analysis.io import read_h5md
    from ucmd_analysis.molecules import barycentric
    from ucmd_analysis.msd import self_msd

    with h5py.File(a.trajectory, "r") as fh:
        t = fh["particles/all/position/time"][()]
    start = int(np.searchsorted(t, t[0] + a.skip_ps - 1e-9))
    tr = read_h5md(a.trajectory, start=start)
    dt = np.diff(tr.times_ps)
    if not np.allclose(dt, dt[0], rtol=1e-6):
        raise SystemExit("frames are not equally spaced")
    sp = tr.system.species
    counts = {n: int(sp[n].count) for n in IONS}
    charges = {n: float(sp[n].formal_charge) for n in IONS}
    com = {n: barycentric(tr, sp[n]) for n in IONS}
    volume = float(np.mean(read_h5md_volumes(a.trajectory, start)))
    nf = len(com[IONS[0]])
    res = {
        "study": "2026-12-16_gruber-vc-nvt-Tm20-long", "criterion": "README, Analysis and criterion",
        "trajectory_frames": nf, "frame_interval_ps": float(dt[0]), "skip_ps": a.skip_ps,
        "span_ps": float(dt[0] * (nf - 1)), "temperature_K": a.temperature_K, "counts": counts,
        "formal_charges": charges, "volume_nm3": volume, "beta_min": BETA_MIN, "factor": FACTOR,
        "max_lag_ps": MAX_LAG_PS, "points_per_decade": POINTS_PER_DECADE,
    }  # fmt: skip
    parts = {"whole": slice(0, nf), "first_half": slice(0, nf // 2), "second_half": slice(nf // 2, nf)}
    for name, sl in parts.items():
        msd = {n: self_msd(com[n][sl]) for n in IONS}
        lags = np.arange(len(msd[IONS[0]])) * float(dt[0])
        try:
            res[name] = evaluate(lags, msd, counts, charges, volume, a.temperature_K)
        except ValueError as e:
            if name == "whole":
                raise
            res[name] = {"error": str(e)}
    a.out.write_text(json.dumps(res, indent=1, ensure_ascii=False) + "\n")
    w = res["whole"]
    print(w["verdict"], w["window_ps"], {n: f"{v:.3e}" for n, v in w["D_m2_per_s"].items()},
          f"kappa_NE {w['kappa_NE_mS_per_cm']:.4f} mS/cm")  # fmt: skip
    return 0


def read_h5md_volumes(path: Path, start: int) -> np.ndarray:
    """Box volumes (nm³) of the frames from `start` on, from the box edges (no positions read)."""
    import h5py

    with h5py.File(path, "r") as fh:
        h = np.asarray(fh["particles/all/box/edges/value"][start:], dtype=np.float64)
    return np.abs(np.linalg.det(h))


if __name__ == "__main__":
    sys.exit(main())
