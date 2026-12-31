"""Does the measured stress correlation G(t) produce the measured transverse motion? No fit and no extrapolation in time.

    memory.py T_K SKIP_ps TMAX_ps TENSOR.npz... -- U.npz...

G(t) from the tensor drives the transverse momentum of a box vector k through  dC/dt = −(k²/ρ) ∫₀ᵗ G(t−t') C(t') dt',  C(0) = M k_B T.
Then ⟨|U(τ)|²⟩ = 2 ∫₀^τ (τ−t) C(t) dt is compared with the measured one (transverse.py), as the ratio of the increase between two lags.
G(t) enters only up to the largest lag, where it is well known. A tensor too large by a factor f gives a ratio predicted/measured of about 1/f²
(smaller where the motion is still partly elastic, where it is 1/f). A ratio below 1 at finite k and rising to 1 for k → 0 is the known k dependence of η.
"""

import sys

import numpy as np

from greenkubo import acf
from transverse import AMU_PER_NM_PS_IN_MPAS, KB, msd, shells

BAR = 1e5 / (1.66053906660e-27 / 1e-9 / 1e-24)  # bar -> amu/(nm ps²)


def stress_correlation(files, T, skip, tmax, stride):
    out = []
    for f in files:
        z = np.load(f)
        p = z["p"][:, z["t"] >= z["t"][0] + skip]
        d = np.concatenate([p[:3] - p[:3].mean(0), p[3:]])
        n = round(tmax / float(z["dt"])) + 1
        g = acf(d, n)
        out.append((0.1 * g[:3].sum(0) + 0.2 * g[3:].sum(0)) * BAR**2 * float(z["volume"]) / (KB * T))
    return np.array(out), float(z["dt"])


def transverse_msd(G, dt, k2, rho, c0):
    """⟨|U|²⟩ on the grid of G; trapezoid Volterra solver."""
    n = len(G)
    a = k2 / rho
    C, conv = np.empty(n), np.zeros(n)
    C[0] = c0
    gr = G[::-1]
    for i in range(1, n):
        # conv_i = ∫ G(t_i − t') C(t') dt' ; C_i = C_{i−1} − a dt (conv_i + conv_{i−1})/2, implicit in C_i through G_0 C_i dt/2
        known = dt * (gr[n - 1 - i : n - 1] @ C[:i] - 0.5 * G[i] * C[0])
        C[i] = (C[i - 1] - 0.5 * a * dt * (known + conv[i - 1])) / (1 + 0.25 * a * dt * dt * G[0])
        conv[i] = known + 0.5 * dt * G[0] * C[i]
    I = np.r_[0, np.cumsum((C[1:] + C[:-1]) / 2)] * dt
    return 2 * np.r_[0, np.cumsum((I[1:] + I[:-1]) / 2)] * dt


def main() -> None:
    T, skip, tmax = map(float, sys.argv[1:4])
    cut = sys.argv.index("--")
    tens, us = sys.argv[4:cut], sys.argv[cut + 1 :]
    G, dt = stress_correlation(tens, T, skip, tmax, 1)
    z = np.load(us[0])
    vol, M = float(z["box"].prod()), float(z["total"])
    dtu = float(z["t"][1] - z["t"][0])
    # comparison windows in ps
    wins = [(a, b) for a, b in ((4, 10), (10, 20), (20, 40), (40, 80), (4, 40), (10, 60)) if b <= tmax]
    print(f"T {T}  M/V {M / vol * 1.66053906660e-27 / 1e-27:.1f} kg/m3  L {vol ** (1 / 3):.4f} nm  tensor runs {len(tens)}, U runs {len(us)}")
    print(
        "running eta (mPa s) at "
        + ", ".join(f"{t} ps: {np.trapezoid(G.mean(0)[: round(t / dt) + 1], dx=dt) * AMU_PER_NM_PS_IN_MPAS:.3f}" for t in (5, 10, 20, 40) if t <= tmax)
    )
    for s in shells(4):
        k2 = s * (2 * np.pi) ** 2 / vol ** (2 / 3)
        grid = np.unique([round(x / dtu) for w in wins for x in w])
        u = np.concatenate([2 * msd(np.load(f)[f"u{s}"][:, np.load(f)["t"] >= (500 if dtu > 1 else 100)], grid) for f in us], axis=1)
        pred_all = transverse_msd(G.mean(0), dt, k2, M / vol, M * KB * T)
        jack = [transverse_msd(np.delete(G, i, 0).mean(0), dt, k2, M / vol, M * KB * T) for i in range(len(G))] if len(G) > 2 else []
        line = []
        for a, b in wins:
            ia, ib = np.searchsorted(grid, [round(a / dtu), round(b / dtu)])
            m = u[ib] - u[ia]
            meas, se = m.mean(), m.std(ddof=1) / np.sqrt(m.size)
            f = lambda c: c[round(b / dt)] - c[round(a / dt)]  # noqa: B023
            j = np.array([f(c) for c in jack])
            sj = np.sqrt((len(j) - 1) / len(j) * ((j - j.mean()) ** 2).sum()) if len(j) else np.nan
            r = f(pred_all) / meas
            line.append(f"{a}-{b}: {r:.3f}({r * np.hypot(se / meas, sj / f(pred_all)):.3f})")
        print(f"  k {k2**0.5:.3f}/nm  predicted/measured  " + "  ".join(line))


if __name__ == "__main__":
    main()
