"""Shear viscosity from the stored tensor, own code, no fit. Usage: greenkubo.py T_K SKIP_ps SEGMENT_ps LAG,LAG,... TENSOR.npz...

Stress: the six independent elements of the symmetric traceless tensor, contracted. For an isotropic liquid
    ⟨P'_ab(0) P'_ab(t)⟩ summed over all nine a,b = 10 G(t), G the correlation function of one off-diagonal element,
so off-diagonal elements enter twice (weight 2/10 each) and the traceless diagonal with weight 1/10 each. Printed separately too: the three
off-diagonal elements alone, and the diagonal alone (sum of the three diagonal ones = 4 G).
GK: V/(k_B T) ∫₀ᵗ G by the trapezoid rule, nothing subtracted. Helfand: V/(2 k_B T) d/dt ⟨(∫₀ᵗ P')²⟩ over the last fifth of the lag.
Errors: standard error over the segments.
"""

import json
import sys

import numpy as np

KB = 1.380649e-23


def acf(x: np.ndarray, n: int) -> np.ndarray:
    m = x.shape[-1]
    f = np.fft.rfft(x, 2 * m)
    return np.fft.irfft(f * f.conj(), 2 * m)[..., :n] / (m - np.arange(n))


def main() -> None:
    T, skip, seg = map(float, sys.argv[1:4])
    lags = [float(v) for v in sys.argv[4].split(",")]
    rows = []
    for f in sys.argv[5:]:
        z = np.load(f)
        dt, V = float(z["dt"]), float(z["volume"])
        p = z["p"][:, z["t"] >= z["t"][0] + skip]
        n = round(seg / dt)
        c = V * 1e-27 / (KB * T) * 1e10 * 1e-12 * 1e3  # bar² ps -> mPa s
        k = [round(v / dt) for v in lags]
        for s in range(p.shape[1] // n):
            x = p[:, s * n : (s + 1) * n]
            d = x[:3] - x[:3].mean(0)
            g = acf(np.concatenate([d, x[3:]]), max(k) + 1)
            run = lambda y: np.r_[0, np.cumsum((y[1:] + y[:-1]) / 2)][k] * dt * c  # noqa: B023
            off, dia = run(g[3:].mean(0)), run(g[:3].sum(0) / 4)
            both = 0.6 * off + 0.4 * dia
            h = np.cumsum(np.concatenate([d, x[3:]]), axis=1) * dt
            w = np.array([0.1, 0.1, 0.1, 0.2, 0.2, 0.2])
            hel = []
            for m in k:
                m0 = max(1, int(0.8 * m))
                a, b = (w @ ((h[:, q:] - h[:, :-q]) ** 2).mean(1) for q in (m0, m))
                hel.append((b - a) / ((m - m0) * dt) / 2 * c)
            rows.append([off, dia, both, hel])
    r = np.array(rows)  # segments, kind, lag
    out = {"T_K": T, "segments": len(r), "segment_ps": seg, "lag_ps": lags}
    for i, name in enumerate(("off_diagonal", "diagonal", "all", "helfand")):
        out[name] = [[round(float(a), 4), round(float(b), 4)] for a, b in zip(r[:, i].mean(0), r[:, i].std(0, ddof=1) / len(r) ** 0.5)]
    print(json.dumps(out))


if __name__ == "__main__":
    main()
