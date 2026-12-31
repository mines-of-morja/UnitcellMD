"""Stiffness and time of the slow stress: G(t) from the tensor, smoothed over the bond oscillations. Usage: buildup.py T_K SKIP_ps ETA0 SE TENSOR.npz...

ETA0 is the full viscosity from transverse.py (k → 0); the integral of G beyond the last lag used here is not taken from G.
Prints G smoothed with a Gaussian of 0.1 ps (relative 0.15 later), the running integral, and for cuts at 0.5, 1 and 5 ps: η_fast, G_s = G(cut), and
τ_s = (η0 − η_fast)/G_s. Errors: jackknife over the runs.
"""

import json
import sys

import numpy as np
from memory import stress_correlation
from transverse import AMU_PER_NM_PS_IN_MPAS

GPA = 1.66053906660e-27 / 1e-9 / 1e-24 / 1e9  # amu/(nm ps²) -> GPa


def smooth(G, dt, t):
    w = max(0.1, 0.15 * t)
    x = np.arange(len(G)) * dt
    g = np.exp(-0.5 * ((x - t) / w) ** 2)
    # local straight line, so that the slope does not bias the value
    A = np.stack([np.ones_like(x), x - t], 1) * np.sqrt(g)[:, None]
    return np.linalg.lstsq(A, G * np.sqrt(g), rcond=None)[0][0]


def main() -> None:
    T, skip, eta0, se0 = map(float, sys.argv[1:5])
    G, dt = stress_correlation(sys.argv[5:], T, skip, 40.0, 1)
    n = len(G)
    times = [0.3, 0.5, 1, 2, 5, 10, 20]
    sets = [G.mean(0)] + [np.delete(G, i, 0).mean(0) for i in range(n)]

    def quantities(g):
        run = np.r_[0, np.cumsum((g[1:] + g[:-1]) / 2)] * dt * AMU_PER_NM_PS_IN_MPAS
        gs = [smooth(g, dt, t) * GPA for t in times]
        ru = [np.interp(t, np.arange(len(g)) * dt, np.convolve(run, np.ones(33) / 33, "same")) for t in times]
        return np.array(gs), np.array(ru), g[0] * GPA

    q = [quantities(g) for g in sets]
    err = lambda k: np.sqrt((n - 1) * np.var([x[k] for x in q[1:]], axis=0))  # noqa: E731
    gs, ru, g0 = q[0]
    eg, er = err(0), err(1)
    out = {"T_K": T, "eta0": [eta0, se0], "G_at_zero_GPa": round(g0, 2)}
    for i, t in enumerate(times):
        slow = eta0 - ru[i]
        tau = slow / gs[i]  # mPa s / GPa = ps
        out[f"{t} ps"] = {"G_GPa": [round(gs[i], 4), round(eg[i], 4)], "eta_until": [round(ru[i], 3), round(er[i], 3)],
                          "tau_ps": [round(tau, 2), round(tau * np.hypot(eg[i] / gs[i], np.hypot(se0, er[i]) / slow), 2)]}  # fmt: skip
    print(json.dumps(out))


if __name__ == "__main__":
    main()
