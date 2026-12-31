"""Stress relaxation from both sides: the tensor (short times) and the transverse motion (long times), joined in one spectrum.

    relaxation.py cache T_K SKIP_ps OUT.npz TENSOR.npz                    G(t) of one run up to 40 ps, in GPa
    relaxation.py fit T_K LABEL OUT.json G.npz... -- U.npz...

1. η(z) = ∫ G(t) e^{−zt} dt from the motion alone: with M(t) = ⟨|U(t)|²⟩ and its Laplace transform M(z), C(z) = z² M(z)/2 and
   η(z) = (ρ/k²)(M k_B T/C(z) − z), exact in linear hydrodynamics with memory. Taken for the three smallest box vectors at 1/z = 10 … ZMAX ps and
   extrapolated to k = 0 at each z (1/η linear in k²). η0 is the value at the largest 1/z extrapolated by the fit below.
2. One spectrum G(t) = Σ g_i e^{−t/τ_i}, g_i ≥ 0, τ_i on a logarithmic grid, to the tensor's running integral between 0.5 and 20 ps and to
   η(z), each weighted with its error. η = Σ g_i τ_i. From it: G_s = G(cut), η_fast = η − ∫_cut G, mean time τ_s = ∫_cut G / G_s.
Errors: the whole fit repeated on resampled runs (tensor) and resampled box-vector series (motion).
"""

import json
import sys

import numpy as np

KB = 1.380649e-23 * 6.02214076e23 * 1e-3
MPAS = 1.66053906660e-27 / 1e-9 / 1e-12 * 1e3  # amu/(nm ps) -> mPa s
CUTS = (0.5, 1.0, 5.0)


def cache(T, skip, out, src):
    from memory import stress_correlation

    G, dt = stress_correlation([src], T, skip, 40.0, 1)
    np.savez(out, G=G[0] * MPAS / 1.0, dt=dt)  # mPa s / ps = GPa
    print(out.split("/")[-1], "G(0) GPa", round(G[0][0] * MPAS, 2))


def msd_all(x, n_lag):
    """⟨(x(t+τ) − x(t))²⟩ for lags 0..n_lag−1; x (series, frames)."""
    n = x.shape[1]
    x = x - x.mean(1, keepdims=True)
    f = np.fft.rfft(x, 2 * n)
    a = np.fft.irfft(f * f.conj(), 2 * n)[:, :n_lag].real
    s = np.cumsum(np.c_[np.zeros(len(x)), x**2], axis=1)
    m = np.arange(n_lag)
    return (s[:, n - m] + s[:, [n]] - s[:, m] - 2 * a) / (n - m)


def nnls(A, b, it=400):
    """Lawson–Hanson, small problems."""
    n = A.shape[1]
    P = np.zeros(n, bool)
    x = np.zeros(n)
    w = A.T @ b
    for _ in range(it):
        if P.all() or w[~P].max() < 1e-10 * abs(A.T @ b).max():
            break
        j = np.argmax(np.where(P, -np.inf, w))
        P[j] = True
        while True:
            s = np.zeros(n)
            s[P] = np.linalg.lstsq(A[:, P], b, rcond=None)[0]
            if s[P].min() > 0:
                break
            bad = P & (s <= 0)
            alpha = (x[bad] / (x[bad] - s[bad])).min()
            x = x + alpha * (s - x)
            P &= x > 1e-14
            x[~P] = 0
        x = s
        w = A.T @ (b - A @ x)
    return x


def eta_z(Mcurves, dt, z, k2, T, mass, vol):
    """η(z) in mPa s from the mean MSD curve (lags 0..n−1)."""
    t = np.arange(len(Mcurves)) * dt
    out = []
    n = len(t)
    a, b = np.polyfit(t[n // 2 :], Mcurves[n // 2 :], 1)  # straight continuation beyond the last lag
    for zz in z:
        e = np.exp(-zz * t)
        integ = np.trapezoid(Mcurves * e, dx=dt) + e[-1] * ((a * t[-1] + b) / zz + a / zz**2)
        C = zz**2 * integ / 2
        out.append(mass / vol / k2 * (mass * KB * T / C - zz) * MPAS)
    return np.array(out)


def fit(T, label, out, gfiles, ufiles):
    rng = np.random.default_rng(1)
    zmax = {"T45": 200, "T25": 300, "T10": 500, "Tm5": 800, "Tm20": 1500, "emc": 45}.get(label.split("_")[0], 100)
    tz = np.geomspace(10, zmax, 9)
    skip = 100 if "emc" in label or "gk" in label else 500
    G = np.array([np.load(f)["G"] for f in gfiles])
    dtg = float(np.load(gfiles[0])["dt"])
    run = np.concatenate([np.zeros((len(G), 1)), np.cumsum((G[:, 1:] + G[:, :-1]) / 2, axis=1)], axis=1) * dtg
    tg = np.geomspace(0.5, 20, 14)
    ker = round(0.1 / dtg) | 1
    grid = np.arange(run.shape[1]) * dtg
    rs = np.array([np.interp(tg, grid, np.convolve(r, np.ones(ker) / ker, "same")) for r in run])
    curves = {}
    for s in (1, 2, 3):
        parts = []
        for f in ufiles:
            d = np.load(f)
            t = d["t"]
            dtu = float(t[1] - t[0])
            x = d[f"u{s}"][:, t >= t[0] + skip]
            nl = min(round(4 * zmax / dtu), x.shape[1] // 3)
            m = 2 * msd_all(x, nl)
            parts.append(m.reshape(-1, 4, nl).mean(1))  # one curve per box vector
        nl = min(p.shape[1] for p in parts)
        curves[s] = np.concatenate([p[:, :nl] for p in parts])
    vol, mass = float(d["box"].prod()), float(d["total"])
    k2 = np.array([s * (2 * np.pi) ** 2 / vol ** (2 / 3) for s in (1, 2, 3)])

    def motion(pick):
        e = np.array([eta_z(curves[s][pick[s]].mean(0), dtu, 1 / tz, k2[i], T, mass, vol) for i, s in enumerate((1, 2, 3))])
        return e

    def sample(first=False):
        pick = {s: np.arange(len(c)) if first else rng.integers(0, len(c), len(c)) for s, c in curves.items()}
        return rs[np.arange(len(G)) if first else rng.integers(0, len(G), len(G))].mean(0), motion(pick)

    r0, e0 = sample(True)
    boot = [sample() for _ in range(60)]
    se_r = np.std([b[0] for b in boot], axis=0)
    se_e = np.std([b[1] for b in boot], axis=0)

    def extrapolate(e):
        w = 1 / (se_e / e0**2)
        res = []
        for j in range(len(tz)):
            A = np.stack([np.ones(3), k2], 1) * w[:, j][:, None]
            c = np.linalg.lstsq(A, w[:, j] / e[:, j], rcond=None)[0]
            res.append(1 / c[0])
        return np.array(res)

    x0 = extrapolate(e0)
    bx = [extrapolate(b[1]) for b in boot]
    se_x = np.std(bx, axis=0)
    taus = np.geomspace(0.05, 4 * zmax, 26)
    K1 = taus * (1 - np.exp(-tg[:, None] / taus))
    K2 = taus / (1 + taus / tz[:, None])
    A = np.concatenate([K1 / se_r[:, None], K2 / se_x[:, None]])
    ridge = 0.02 * np.diag(taus / (x0[-1] / len(taus)))  # weak: keeps neighbouring times from trading weight

    def solve(r, x):
        return nnls(np.concatenate([A, ridge]), np.concatenate([r / se_r, x / se_x, np.zeros(len(taus))]))

    def numbers(g):
        eta = g @ taus
        res = [eta]
        for c in CUTS:
            late = g * np.exp(-c / taus)
            res += [late.sum(), eta - late @ taus, late @ taus / late.sum()]
        late = g * np.exp(-0.5 / taus)
        cum = np.array([(late * taus * (1 - np.exp(-t / taus))).sum() for t in np.geomspace(0.5, 5000, 400)])
        res.append(float(np.interp(0.5, cum / (late @ taus), np.geomspace(0.5, 5000, 400))))
        return np.array(res)

    g0 = solve(r0, x0)
    n0 = numbers(g0)
    nb = np.array([numbers(solve(b[0], x)) for b, x in zip(boot, bx, strict=True)])
    se = nb.std(0)
    names = ["eta0_mPa_s"] + [f"{q}_{c:g}ps" for c in CUTS for q in ("G_s_GPa", "eta_fast_mPa_s", "tau_s_ps")] + ["half_of_slow_eta_after_ps"]
    res = {"label": label, "T_K": T, "L_nm": vol ** (1 / 3)} | {n: [round(float(a), 4), round(float(b), 4)] for n, a, b in zip(names, n0, se, strict=True)}
    res["eta_z"] = {"1/z_ps": tz.round(1).tolist(), "k1": e0[0].round(3).tolist(), "k_to_0": x0.round(3).tolist(), "se": se_x.round(3).tolist(),
                    "spectrum": (K2 @ g0).round(3).tolist()}  # fmt: skip
    res["running_tensor"] = {"t_ps": tg.round(2).tolist(), "eta": r0.round(3).tolist(), "se": se_r.round(3).tolist(), "spectrum": (K1 @ g0).round(3).tolist()}
    res["spectrum"] = {"tau_ps": taus.round(4).tolist(), "g_GPa": g0.round(5).tolist()}
    with open(out, "w") as fh:
        json.dump(res, fh, indent=1)
    print(json.dumps({k: v for k, v in res.items() if k not in ("spectrum",)}))


if __name__ == "__main__":
    if sys.argv[1] == "cache":
        cache(float(sys.argv[2]), float(sys.argv[3]), sys.argv[4], sys.argv[5])
    else:
        c = sys.argv.index("--")
        fit(float(sys.argv[2]), sys.argv[3], sys.argv[4], sys.argv[5:c], sys.argv[c + 1 :])
