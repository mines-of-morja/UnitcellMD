"""The project's viscosity estimator (V-1's analyze.py: tdm) on synthetic stress with a known viscosity.

    PYTHONPATH=<ucmd-analysis>/src synthetic.py LABEL T_K N_RUNS RUN_ps SEGMENT_ps REPEATS result/relax_X.json      (needs scipy: tools/oracle/.venv)

The truth: the joint relaxation spectrum of relaxation.py, G(t) = Σ g_i exp(−t/τ_i), η = Σ g_i τ_i.
Gaussian stress with exactly this correlation is made for N_RUNS runs, with the tensor's own component structure (three off-diagonal
elements, three diagonal ones reduced to two), skip 100 ps, and given to the unchanged estimator. Also: the running integral at t_cut/2 (the
project's model-free check) and the coverage of the reported error.
"""

import importlib.util
import json
import sys
from pathlib import Path

import numpy as np
from scipy.signal import lfilter

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("v1", HERE.parent / "2026-11-28_v1-viscosity-gk/analyze.py")
v1 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(v1)


def truth(path):
    """Relaxation strengths (GPa) and times (ps) of relaxation.py's joint spectrum; the sum of products is the true viscosity in mPa s."""
    d = json.loads(Path(path).read_text())["spectrum"]
    g, taus = np.array(d["g_GPa"]), np.array(d["tau_ps"])
    k = g * taus > 1e-6
    return g[k], taus[k]


def synthetic_run(g, taus, n, dt, rng):
    """(5, n) shear components whose correlation is Σ g exp(−t/τ), in mPa s/ps, so that the plain integral is η."""
    x = np.zeros((6, n))
    for gi, ti in zip(g, taus, strict=True):
        a = np.exp(-dt / ti)
        e = rng.standard_normal((6, n)) * np.sqrt(1 - a * a)
        e[:, 0] = rng.standard_normal(6)
        # the sampled correlation integrates (trapezoid) to g dt (1+a)/(1−a)/2 instead of g τ: scaled to g τ
        x += np.sqrt(gi * ti / (dt * (1 + a) / (1 - a) / 2)) * lfilter([1], [1, -a], e, axis=1)
    d = np.sqrt(2) * x[:3]
    return np.concatenate([x[3:], [(d[0] - d[1]) / 2, (d[1] - d[2]) / 2]])


def main() -> None:
    label, T, n_runs, run_ps, seg, reps = sys.argv[1], *map(float, sys.argv[2:7])
    g, taus = truth(sys.argv[7])
    eta0 = float(g @ taus)
    dt = 0.05
    rng = np.random.default_rng(20261231)
    c = v1.c
    unit = (1 / (c.PS_IN_S * c.BAR_IN_PA**2 * 1e3)) ** 0.5  # stress such that running_eta with V = kT returns η
    vol_over = c.BOLTZMANN_J_PER_K * T / c.NM_IN_M**3
    n_lag = int(v1.T_MAX_FRACTION * seg / dt) + 1
    lags = np.arange(n_lag) * dt
    fit, half, cut, sds, edge = [], [], [], [], []
    for r in range(int(reps)):
        curves = []
        for _ in range(int(n_runs)):
            x = synthetic_run(g, taus, round((run_ps - 100) / dt), dt, rng) * unit
            m = round(seg / dt)
            curves += [v1.running_eta(x[:, i * m : (i + 1) * m], dt, vol_over, T, n_lag) for i in range(x.shape[1] // m)]
        out = v1.tdm(np.array(curves), lags, n_boot=20 if r < 15 else 2)
        fit.append(out["eta_mPa_s"])
        half.append(out["plateau_check_mPa_s"])
        cut.append(out["t_cut_ps"])
        edge.append(out["fit"]["tau2_ps"] >= 0.999 * out["t_cut_ps"])
        if r < 15:
            sds.append(out["eta_sd_mPa_s"])
    f, h, ok = np.array(fit), np.array(half), ~np.array(edge)
    q = lambda x: [round(float(x.mean() / eta0), 3), round(float(x.std(ddof=1) / len(x) ** 0.5 / eta0), 3), round(float(x.std(ddof=1) / eta0), 3)]  # noqa: E731
    print(json.dumps({"label": label, "eta0": eta0, "segments": len(curves), "repeats": len(f),
                      "fit/true: mean, se, sd": q(f), "fit/true percentiles 5 50 95": np.percentile(f / eta0, [5, 50, 95]).round(3).tolist(),
                      "fits not at the window's edge: share": round(float(ok.mean()), 2), "their fit/true": q(f[ok]) if ok.sum() > 2 else None,
                      "integral at t_cut/2 / true": q(h), "t_cut median ps": float(np.median(cut)), "reported sd / true sd": round(float(np.mean(sds) / f.std(ddof=1)), 2)}))  # fmt: skip


if __name__ == "__main__":
    main()
