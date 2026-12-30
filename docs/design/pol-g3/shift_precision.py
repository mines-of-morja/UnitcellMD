"""Precision of G2's bound/free peak shift for a C1 spectra segment (synthetic; pol-g3-vibration-check.md §4).

    python3 shift_precision.py [--trials 400] [--seed 1]

Each molecule's band is one Gaussian random coordinate with a Lorentzian spectrum (FWHM gamma,
centre NU0); bound and free molecules have the SAME centre, so every shift found is noise. The
estimator is G2's (studies/2026-12-08_gruber-vc-spectra/analyze.py): per window a Hann-windowed,
8x zero-padded periodogram averaged over the molecules of a class, the peak as the vertex of a
parabola through the highest point and its neighbours, the shift bound - free per window, and the
standard error over windows (ddof = 1). Printed per (gamma, n_bound): the true scatter of the
mean shift over trials, and the median of G2's window SE.

Assumptions (not measured): one mode coordinate per molecule (the fewest degrees of freedom, so
conservative); no background from other modes; molecules independent; the class sizes stay
fixed over the windows. Class means are drawn from a pool of POOL synthetic molecule-windows per
gamma (without replacement within a window). Nothing here is a physical parameter of a model.
"""

from __future__ import annotations

import argparse

import numpy as np

C_CM_PER_PS = 299792458.0 * 100.0 * 1e-12  # speed of light, exact by the SI definition
DT_PS = 0.002  # frame interval of the segment
WINDOW_PS = 10.0  # G2's window
N_WINDOWS = 5  # G2: 60 ps, 10 ps skipped, 10 ps windows
PAD = 8  # G2's zero padding
NU0 = 880.0  # band centre, cm^-1 (only sets where the band sits; not a model value)
N_FREE = 130  # free EC per window in the 7036-atom box (pol-g3-vibration-check.md §4)
POOL = 6000  # synthetic molecule-windows per gamma


def molecule_periodograms(n: int, gamma: float, rng: np.random.Generator) -> tuple[np.ndarray, np.ndarray]:
    """(nu, P) for n molecules: P[k] is the Hann periodogram of one window of molecule k near NU0."""
    m = round(WINDOW_PS / DT_PS)
    long = 4 * m  # synthesize a longer stationary series and cut one window out of it
    f = np.fft.rfftfreq(long, d=DT_PS) / C_CM_PER_PS
    lor = 1.0 / (1.0 + ((f - NU0) / (gamma / 2.0)) ** 2)
    z = rng.standard_normal((n, f.size)) + 1j * rng.standard_normal((n, f.size))
    x = np.fft.irfft(np.sqrt(lor) * z, n=long, axis=1)[:, :m]
    nu = np.fft.rfftfreq(PAD * m, d=DT_PS) / C_CM_PER_PS
    sel = (nu > NU0 - 60.0) & (nu < NU0 + 60.0)
    p = np.abs(np.fft.rfft(x * np.hanning(m), n=PAD * m, axis=1)[:, sel]) ** 2
    return nu[sel], p


def vertex(nu: np.ndarray, s: np.ndarray, lo: float, hi: float) -> float:
    """G2's peak_position: parabola through the highest point in [lo, hi] and its neighbours."""
    idx = np.nonzero((nu >= lo) & (nu <= hi))[0]
    k = int(idx[np.argmax(s[idx])])
    if k == 0 or k == len(s) - 1:
        return float(nu[k])
    y0, y1, y2 = s[k - 1], s[k], s[k + 1]
    den = y0 - 2.0 * y1 + y2
    return float(nu[k] + (0.0 if den == 0 else 0.5 * (y0 - y2) / den) * (nu[1] - nu[0]))


def pool(gamma: float, rng: np.random.Generator) -> tuple[np.ndarray, np.ndarray]:
    """(nu, P) with POOL molecule-window periodograms, built in chunks to bound memory."""
    parts = [molecule_periodograms(500, gamma, rng) for _ in range(POOL // 500)]
    return parts[0][0], np.concatenate([p for _, p in parts])


def one_trial(nu: np.ndarray, p: np.ndarray, n_bound: int, rng: np.random.Generator) -> tuple[float, float]:
    """(mean shift over windows, SE over windows) for one synthetic segment."""
    shifts = []
    for _ in range(N_WINDOWS):
        k = rng.choice(len(p), N_FREE + n_bound, replace=False)
        f = vertex(nu, p[k[:N_FREE]].mean(axis=0), NU0 - 25.0, NU0 + 25.0)
        b = vertex(nu, p[k[N_FREE:]].mean(axis=0), NU0 - 40.0, NU0 + 40.0)
        shifts.append(b - f)
    s = np.asarray(shifts)
    return float(s.mean()), float(s.std(ddof=1) / np.sqrt(len(s)))


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--trials", type=int, default=400)
    ap.add_argument("--seed", type=int, default=1)
    a = ap.parse_args()
    rng = np.random.default_rng(a.seed)
    print(f"window {WINDOW_PS} ps x {N_WINDOWS}, free {N_FREE}; shift noise in cm^-1")
    print("gamma  n_bound  sd(mean shift)  median window SE")
    for gamma in (3.0, 6.0, 12.0, 24.0):
        nu, p = pool(gamma, rng)
        for n_bound in (5, 10, 20, 45):
            r = np.array([one_trial(nu, p, n_bound, rng) for _ in range(a.trials)])
            print(f"{gamma:5.0f}  {n_bound:7d}  {r[:, 0].std(ddof=1):14.2f}  {np.median(r[:, 1]):16.2f}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
