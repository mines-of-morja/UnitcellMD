"""How often would a correct engine fail Step 0's criteria 2 and 3 (README §4.1)?

A simulation, not a measurement. T_on and T_com are AR(1) series around the right mean, with the
exact Gaussian scatter T0 sqrt(2/N_dof), and are judged as `step0.py` judges them: standard errors
from 10 blocks. Assumed: a correlation time of 0.5-1 ps, and T_on independent of T_com.

    python3 false_alarms.py        # about half a minute, needs NumPy only
"""

import numpy as np

T0 = 298.15
WATERS, IONS, BLOCKS, FLOOR = 2000, 216, 10, 0.5
N_ON = 3 * (3 * WATERS + IONS) - 3 * WATERS - 3  # all degrees of freedom, rigid water
N_COM = 3 * (WATERS + IONS) - 3  # molecule centres
GPU = (900, 1.0)  # frames after the first 100 ps, ps between them
CASES = {"before, 20 ps": (180, 0.1), "decided, 60 ps": (580, 0.1)}  # CPU frames after 2 ps


def series(rng, frames, dt, dof, tau, samples):
    """`samples` AR(1) series of a temperature's deviation from its mean, in K."""
    a = np.exp(-dt / tau)
    x = rng.standard_normal((frames, samples))
    for i in range(1, frames):
        x[i] = a * x[i - 1] + np.sqrt(1 - a * a) * x[i]
    return T0 * np.sqrt(2 / dof) * x


def mean_se(x):
    n = len(x) // BLOCKS
    blocks = x[: n * BLOCKS].reshape(BLOCKS, n, -1).mean(1)
    return blocks.mean(0), blocks.std(0, ddof=1) / np.sqrt(BLOCKS)


def rates(tau, cpu, samples=10000, seed=5):
    """Fractions of correct engines that fail, for one correlation time and one CPU run."""
    rng = np.random.default_rng(seed)
    (g_on, sg_on), (g_com, sg_com), (c_on, sc_on), (c_com, sc_com) = (
        mean_se(series(rng, *run, dof, tau, samples)) for run in (GPU, cpu) for dof in (N_ON, N_COM)
    )
    one = np.abs(g_com) > np.maximum(FLOOR, 2 * sg_com)
    two = {f: np.abs(g_on) > np.maximum(f, 2 * sg_on) for f in (0.0, FLOOR)}
    three = {
        k: (np.abs(c_on - g_on) > k * np.hypot(sg_on, sc_on))
        | (np.abs(c_com - g_com) > k * np.hypot(sg_com, sc_com))
        for k in (2.0, 2.7)
    }
    return {
        "criterion 2, 2 SE": two[0.0].mean(),
        "criterion 2, 0.5 K or 2 SE": two[FLOOR].mean(),
        "criterion 3, 2 SE": three[2.0].mean(),
        "criterion 3, 2.7 SE": three[2.7].mean(),
        "gate as first written": (one | two[0.0] | three[2.0]).mean(),
        "gate as decided": (one | two[FLOOR] | three[2.7]).mean(),
    }


if __name__ == "__main__":
    for name, cpu in CASES.items():
        for tau in (0.5, 1.0):
            print(f"CPU run {name}, correlation time {tau} ps")
            for what, rate in rates(tau, cpu).items():
                print(f"  {what:28s} {100 * rate:5.1f} %")
