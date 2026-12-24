"""Rough precision of S0 for the NaCl target of design A1.7 section 9 (an estimate, mine).

    python3 precision_estimate.py          (numpy)

Model: every half-space vector k of the box is one complex Gaussian mode whose autocorrelation
decays as exp(-t/tau_k), tau_k = 1/(D k^2) (design section 6). The time mean of |rho(k)|^2 over a
run of length T then has the relative variance tau_k/T, and the mean over the n_k vectors of a
shell tau_k/(n_k T). The intercept of 1/S = A + L k^2 is fitted with the weights of ucmd-analysis
(`structure_factor.s0`: the number of vectors per shell) over k <= k_max; its relative standard
error is taken as that of S0, and of the TDF of a dilute salt.

What it leaves out: the matrix inversion with the solvent rows, the curvature of S(k) inside the
fit range, and the correlation between the shells. Section 6's rule of thumb (the fitted S0 about
0.6 of the error at the smallest k) is printed beside it. The first run's block error replaces both.

D is an assumption for the estimate only (1.0 and 1.5e-9 m2/s for the salt in SPC/E water), not
a model parameter. Box lengths: Mester & Panagiotopoulos 2015, SI Table IV volumes (500 water)
scaled to the study's 4000 and 2000 water.
"""

from __future__ import annotations

import itertools
import math

import numpy as np

K_MAX_NM = 4.0  # the criterion's fit range, nm^-1
BOXES = (  # label, cube edge in nm
    ("4000 water, 1 mol/kg", (8 * 15.18) ** (1 / 3)),
    ("4000 water, 3 mol/kg", (8 * 15.73) ** (1 / 3)),
    ("2000 water, 3 mol/kg", (4 * 15.73) ** (1 / 3)),
)
D_NM2_PER_PS = (1.0e-3, 1.5e-3)  # 1.0 and 1.5e-9 m^2/s
RUN_NS = (40.0, 60.0, 100.0)


def shells(edge_nm: float, k_max: float) -> tuple[np.ndarray, np.ndarray]:
    """|k|^2 (nm^-2) of the shells of a cubic box and their number of half-space vectors."""
    n = math.floor(k_max * edge_nm / (2 * math.pi))
    count: dict[int, int] = {}
    for t in itertools.product(range(-n, n + 1), repeat=3):
        if t > (0, 0, 0):
            m2 = sum(x * x for x in t)
            count[m2] = count.get(m2, 0) + 1
    unit = (2 * math.pi / edge_nm) ** 2
    keep = sorted(m2 for m2 in count if m2 * unit <= k_max**2 * (1 + 1e-12))
    return np.array(keep) * unit, np.array([count[m2] for m2 in keep], dtype=float)


def relative_se(edge_nm: float, d: float, run_ps: float) -> tuple[float, float, int]:
    """(relative SE of the fitted intercept, relative SE of S at the smallest k, shells)."""
    k2, n = shells(edge_nm, K_MAX_NM)
    var = 1.0 / (d * k2) / (n * run_ps)
    x = np.stack([np.ones_like(k2), k2], axis=1)
    g = np.linalg.solve(x.T @ (n[:, None] * x), (x * n[:, None]).T)
    return float(math.sqrt(np.sum(g[0] ** 2 * var))), float(math.sqrt(var[0])), len(k2)


def main() -> None:
    print(f"k <= {K_MAX_NM} nm^-1; SE relative to S0")
    for label, edge in BOXES:
        for d in D_NM2_PER_PS:
            tau = 1.0 / (d * (2 * math.pi / edge) ** 2)
            for t in RUN_NS:
                fit, kmin, n = relative_se(edge, d, t * 1e3)
                print(
                    f"{label}, L {edge:.2f} nm, D {d * 1e3:.1f}e-9 m2/s, tau(k_min) {tau:4.0f} ps, "
                    f"{t:3.0f} ns: S(k_min) {kmin:5.1%}, fit ({n} shells) {fit:5.1%}, "
                    f"section 6 rule {0.6 * kmin:5.1%}"
                )


if __name__ == "__main__":
    main()
