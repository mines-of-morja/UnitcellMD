"""Viscosity without the pressure tensor: the transverse momentum density in Einstein form (README §2).

    transverse.py displace CENTRES.npz OUT.npz                              U(t) of every box vector (once per run)
    transverse.py eta T_K LAG_MIN_ps LAG_MAX_ps [--skip PS] [--out FILE] U.npz...

For every box vector k = 2π n/L of a shell |n|² and both polarizations e ⟂ k:
    U(t) = Σ_frames Σ_i M_i (Δr_i·e) exp(−i k·(r_i(t)+r_i(t+Δ))/2),     ⟨|U(t+τ) − U(t)|²⟩ → 2 τ S(k),     η(k) = M k_B T ρ / (k² S(k)).
S(k) is the slope between LAG_MIN and LAG_MAX. Lags below the stress relaxation time give a slope that is too high (η too low).
Errors: standard error over the independent series (runs × vectors × polarizations × real and imaginary part), and, separately, over the runs.
"""

import argparse
import itertools
import json
import sys

import numpy as np

KB = 1.380649e-23 * 6.02214076e23 * 1e-3  # kJ/(mol K) = amu nm²/ps²/K
AMU_PER_NM_PS_IN_MPAS = 1.66053906660e-27 / 1e-9 / 1e-12 * 1e3


def shells(n2max: int) -> dict[int, list[tuple[int, int, int]]]:
    out: dict[int, list] = {}
    for n in itertools.product(range(-2, 3), repeat=3):  # one of each pair ±n
        if n > (0, 0, 0) and sum(a * a for a in n) <= n2max:
            out.setdefault(sum(a * a for a in n), []).append(n)
    return out


def polarizations(n) -> np.ndarray:
    u = np.array(n, float) / np.linalg.norm(n)
    a = np.eye(3)[np.argmin(np.abs(u))]
    e1 = np.cross(u, a)
    e1 /= np.linalg.norm(e1)
    return np.stack([e1, np.cross(u, e1)])


def msd(x: np.ndarray, lags: np.ndarray) -> np.ndarray:
    """⟨(x(t+τ) − x(t))²⟩ over all origins; x is (series, frames)."""
    return np.array([((x[:, m:] - x[:, :-m]) ** 2).mean(axis=1) for m in lags])


def displacement(r: np.ndarray, mass: np.ndarray, box: np.ndarray, n) -> np.ndarray:
    """U(t) as (4, frames): two polarizations × (real, imaginary), amu nm."""
    k = 2 * np.pi * np.array(n) / box
    e = polarizations(n)
    dr = np.diff(r, axis=0)
    phase = np.exp(-1j * ((r[:-1] + r[1:]) @ k) / 2)
    out = []
    for p in e:
        inc = ((dr @ p) * mass * phase).sum(axis=1)
        out += [np.r_[0, np.cumsum(inc.real)], np.r_[0, np.cumsum(inc.imag)]]
    return np.array(out)


def displace(src: str, out: str, n2max: int = 4) -> None:
    z = np.load(src, allow_pickle=True)
    r, mass, box = z["r"], z["mass"], z["box"]
    if abs(z["box_last"] - box).max() > 1e-6:
        raise ValueError("NPT run: the box changes")
    r = r - (np.einsum("fia,i->fa", r, mass) / mass.sum())[:, None]
    u = {f"u{s}": np.concatenate([displacement(r, mass, box, n) for n in vecs]) for s, vecs in shells(n2max).items()}
    np.savez(out, t=z["t"], box=box, total=mass.sum(), **u)


def main() -> None:
    if sys.argv[1] == "displace":
        return displace(*sys.argv[2:4])
    del sys.argv[1]
    ap = argparse.ArgumentParser()
    ap.add_argument("T", type=float)
    ap.add_argument("lag_min", type=float)
    ap.add_argument("lag_max", type=float)
    ap.add_argument("files", nargs="+")
    ap.add_argument("--skip", type=float, default=500.0)
    ap.add_argument("--n2max", type=int, default=4)
    ap.add_argument("--out")
    ap.add_argument("--curve", action="store_true", help="print η(k) from the slope between neighbouring lags")
    a = ap.parse_args()
    sh = shells(a.n2max)
    curves: dict[int, list] = {s: [] for s in sh}  # per run: (lags, series)
    lag_ps = None
    for f in a.files:
        z = np.load(f)
        t, box, total = z["t"], z["box"], float(z["total"])
        keep = t >= t[0] + a.skip
        dt = float(t[1] - t[0])
        grid = np.unique(np.round(np.geomspace(1, a.lag_max / dt, 24)).astype(int))
        grid = np.unique(np.r_[grid, round(a.lag_min / dt), round(a.lag_max / dt)])
        lag_ps = grid * dt
        vol = float(box.prod())
        for s in sh:
            curves[s].append(2 * msd(z[f"u{s}"][:, keep], grid))  # × 2: |U|² = Re² + Im², each entry then estimates the whole
    res = {"T_K": a.T, "lag_ps": [a.lag_min, a.lag_max], "runs": len(a.files), "L_nm": float(vol ** (1 / 3)), "shells": {}}
    pref = total * KB * a.T * (total / vol) * AMU_PER_NM_PS_IN_MPAS
    i, j = np.searchsorted(grid, [round(a.lag_min / dt), round(a.lag_max / dt)])
    for s, c in curves.items():
        k2 = s * (2 * np.pi) ** 2 / vol ** (2 / 3)
        per_run = np.array([(x[j] - x[i]).mean() / (lag_ps[j] - lag_ps[i]) / 2 for x in c])
        every = np.concatenate([(x[j] - x[i]) / (lag_ps[j] - lag_ps[i]) / 2 for x in c])
        S, se = every.mean(), every.std(ddof=1) / np.sqrt(len(every))
        eta = pref / (k2 * S)
        res["shells"][s] = {"k_per_nm": float(np.sqrt(k2)), "eta_mPa_s": float(eta), "se": float(eta * se / S),
                            "se_runs": float(eta * per_run.std(ddof=1) / np.sqrt(len(per_run)) / S) if len(c) > 1 else None}  # fmt: skip
        if a.curve:
            mean = np.mean([x.mean(1) for x in c], axis=0)
            loc = np.diff(np.r_[0, mean]) / np.diff(np.r_[0, lag_ps]) / 2
            print(s, " ".join(f"{t:g}:{pref / (k2 * v):.2f}" for t, v in zip(lag_ps, loc, strict=True)))
    # extrapolation to k = 0 over the three smallest shells, both forms, weights from the errors
    k2 = np.array([v["k_per_nm"] ** 2 for v in list(res["shells"].values())[:3]])
    y = np.array([v["eta_mPa_s"] for v in list(res["shells"].values())[:3]])
    e = np.array([v["se"] for v in list(res["shells"].values())[:3]])
    order = np.argsort(k2)
    k2, y, e = k2[order], y[order], e[order]
    for name, yy, ee, back in (("1/eta linear in k2", 1 / y, e / y**2, True), ("eta linear in k2", y, e, False)):
        A = np.stack([np.ones(3), k2], 1) / ee[:, None]
        cov = np.linalg.inv(A.T @ A)
        c0 = cov @ A.T @ (yy / ee)
        v, s = c0[0], np.sqrt(cov[0, 0])
        res["eta0_" + name.replace(" ", "_")] = [float(1 / v), float(s / v**2)] if back else [float(v), float(s)]
    text = json.dumps(res, indent=1)
    if a.out:
        with open(a.out, "w") as fh:
            fh.write(text + "\n")
    print(text)


if __name__ == "__main__":
    main()
