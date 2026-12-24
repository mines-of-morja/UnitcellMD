"""How well can seven runs fix t+? Written and run before any trajectory was read; the numbers are quoted in README.md.

    ucmd-analysis/.venv/bin/python studies/2026-12-24_m1-tplus-v2/planning/expected_error.py

The two collective ion displacements are replaced by ideal Gaussian walks, with this study's estimator and pooling:
7 runs, 5 blocks of 475 frames, 4 ps, 10-50 % of a block. The size of the box does not enter, because the relative
noise of one collective coordinate does not depend on the number of ions. The ions' D and kappa/kappa_NE are V-2's
(v2.json); how the correlations split between L+- and the like-ion terms is what the study measures, so both ends are
computed. Real ions are not ideal walkers at these lags, so this is a lower bound of the error.
"""

import json
import statistics as st
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).absolute().parents[1]))
from ucmd_analysis.fit import slope
from ucmd_analysis.msd import cross_msd, msd_series

import tplus as tp

STUDIES, RUNS, FRAMES, DT_PS = 400, 7, 475, 4.0
TARGETS = tp.REPO / "docs/research/targets/targets.json"


def one_study(rng: np.random.Generator, cov: np.ndarray) -> tuple[float, float, float]:
    """Pooled t+, its jackknife SE, and the relative SD of kappa between the runs."""
    root, lags, lij = np.linalg.cholesky(cov), np.arange(FRAMES) * DT_PS, np.zeros((RUNS, 3))
    for run in lij:
        for _ in range(tp.v2.BLOCKS):
            x = np.cumsum(rng.normal(size=(FRAMES, 3, 2)) @ root.T, axis=0)
            p, m = x[:, :, 0], x[:, :, 1]
            run += [slope(lags, y, tp.WINDOW) for y in (msd_series(p), msd_series(m), cross_msd(p, m))]
    t = [tp.t_plus(*np.delete(lij, k, axis=0).mean(axis=0)) for k in range(RUNS)]
    kappa = lij[:, 0] + lij[:, 1] - 2 * lij[:, 2]
    se = np.sqrt((RUNS - 1) / RUNS * ((t - np.mean(t)) ** 2).sum())
    return tp.t_plus(*lij.mean(axis=0)), float(se), float(kappa.std(ddof=1) / kappa.mean())


def main() -> None:
    runs = json.loads(tp.V2_RESULT.read_text())["runs"]
    d_p, d_m = (st.fmean(r[f"D_{ion}_blocks"] for r in runs) * 1e11 for ion in ("Li", "PF6"))
    kappas = [r["kappa"] for r in runs]
    ratio = st.fmean(kappas) / st.fmean(r["kappa_NE_blocks"] for r in runs)
    print(f"V-2: D+ {d_p:.2f}, D- {d_m:.2f} e-11 m2/s, kappa/kappa_NE {ratio:.2f}, "
          f"SD of kappa between runs {st.stdev(kappas) / st.fmean(kappas):.0%}")  # fmt: skip
    cross = (d_p + d_m) * (1 - ratio) / 2
    rng = np.random.default_rng(20261224)
    for name, cov in (("all of it in L+-", [[d_p, cross], [cross, d_m]]),
                      ("all of it in L++ and L--", [[d_p * ratio, 0], [0, d_m * ratio]])):  # fmt: skip
        out = np.array([one_study(rng, np.array(cov)) for _ in range(STUDIES)])
        print(f"{name}: t+ {tp.t_plus(cov[0][0], cov[1][1], cov[0][1]):.2f}, scatter of the pooled t+ "
              f"{out[:, 0].std():.3f}, median jackknife SE {np.median(out[:, 1]):.3f}, SD of kappa between runs "
              f"{out[:, 2].mean():.0%}")  # fmt: skip
    # rule R1 of ucmd-inverse: |g+ - g-| > 2 SD with g+ - g- = logit(t_exp) - logit(t_MD), errors to first order
    doc = json.loads(TARGETS.read_text())
    row = next(r for r in doc["rows"] if r.get("ledger_id") == "landesfeind2019_tplus_1M_20C_ec_emc")
    t_exp, sd_exp, se_md = row["value"], doc["bands"]["T4"]["absolute"], 0.06
    t = np.linspace(0.02, 0.9, 881)
    gap = np.log(t_exp / (1 - t_exp)) - np.log(t / (1 - t))
    sd = np.hypot(sd_exp / (t_exp * (1 - t_exp)), se_md / (t * (1 - t)))
    resolved = t[np.abs(gap) > 2 * sd]
    print(f"R1 names an ion only if M1's t+ (SOL) is at least {resolved.min():.2f} "
          f"(measured {t_exp} +- {sd_exp}, M1 +- {se_md})")  # fmt: skip


if __name__ == "__main__":
    main()
