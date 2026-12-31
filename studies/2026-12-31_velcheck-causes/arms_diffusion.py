"""A causal test from runs that already exist: how fast is neat EMC or DMC when ONE kind of term of M1 is changed?

EMC: LJ depth x 0.85 and x 0.70 (SC-7 step 1a), depth x 0.751 with sigma x 0.98 (step 1b), charges / 1.14 (B1) and R1's
charges on M1's LJ (B2, cohesion step 2). DMC: B1 and B2. All 2 ns NPT at 25 C with the same Langevin thermostat
(1/ps) and barostat, 500 molecules, each at its own density. These runs were made for density and heat of
vaporization; diffusion was never read from them. No arm is a model.

Expectation, written and committed before any D was computed: the four DMC models of Wei et al. 2026 give
d ln D / d(dHvap) = -0.078 per kJ/mol (-0.090 without GROMOS). So LJ x 0.85 should be about 2.0, x 0.70 about 3.9 and
step 1b about 3 times as fast as M1; B1 and B2 by the same slope from their own dHvap.
Reading, fixed now: s_LJ is the slope of ln D against dHvap through M1 and the LJ arms, s_q the same for the charge arms.
  s_LJ and s_q agree within 2 combined SE: speed follows the cohesion, whichever term makes it.
  they do not agree: the terms act on the motion by themselves, and "too cohesive" is not the whole cause.
  the arms with the right dHvap (x 0.70, step 1b) less than 2.77^(1/3) = 1.4 times faster than M1: "too cohesive" is refuted.
Langevin friction slows all arms, the fast ones relatively more, so the ratios are lower bounds for a fast arm. Only ratios are read.

    HDF5_USE_FILE_LOCKING=FALSE ucmd-analysis/.venv/bin/python arms_diffusion.py UCMD_ROOT RUNS STEP2_CHECKOUT
STEP2_CHECKOUT: a checkout of the branch of cohesion step 2, for its md_point(). Writes arms_diffusion.json.
"""

import importlib.util
import json
import sys
from pathlib import Path

import h5py
import numpy as np

HERE = Path(__file__).resolve().parent
SKIP_PS = 500.0
LAGS_PS = (50.0, 300.0)
GROUPS = 10


def whole_centres(fh, skip_ps):
    """Molecule centres in units of the box edge, continuous in time, at times after the skip; and the mean edge."""
    g = fh["particles/all"]
    t = g["position/time"][()]
    keep = np.flatnonzero(t >= skip_ps - 1e-6)
    mass, mol = g["mass"][()], g["molecule_index"][()]
    n = int(mol.max()) + 1
    per = len(mol) // n
    assert np.array_equal(mol, np.repeat(np.arange(n), per))
    w = mass[:per] / mass[:per].sum()
    edges = g["box/edges/value"][keep].astype(float)
    edges = np.array([np.diag(e) for e in edges]) if edges.ndim == 3 else edges
    out = np.empty((len(keep), n, 3))
    for k, i in enumerate(keep):
        x = g["position/value"][i].astype(float).reshape(n, per, 3)
        x -= edges[k] * np.round((x - x[:, :1]) / edges[k])
        out[k] = np.einsum("a,mac->mc", w, x) / edges[k]
    step = np.diff(out, axis=0)
    step -= np.round(step)  # the volume moves are taken out by the scaled coordinates
    out = np.concatenate([out[:1], out[:1] + np.cumsum(step, axis=0)])
    out -= out.mean(axis=1, keepdims=True)
    return t[keep], out, float(edges.mean())


def msd(x):
    """Mean square displacement per molecule and lag, all time origins."""
    n = len(x)
    f = np.fft.rfft(x, n=2 * n, axis=0)
    acf = np.fft.irfft((np.abs(f) ** 2).sum(axis=2), n=2 * n, axis=0)[:n]
    sq = np.concatenate([np.zeros((1, x.shape[1])), np.cumsum((x**2).sum(axis=2), axis=0)])
    lag = np.arange(n)
    head, tail = sq[n - lag], sq[n] - sq[lag]
    return (head + tail - 2 * acf) / (n - lag)[:, None]


def diffusion(path):
    """D in 1e-9 m2/s from lags of 50 to 300 ps, its error over ten groups of molecules, and the log-log slope."""
    with h5py.File(path, "r") as fh:
        t, x, edge = whole_centres(fh, SKIP_PS)
    out = fit(t, x, edge)
    # added after the first result: the error over molecules does not see slow drifts, the two halves of the run do
    h = len(t) // 2
    out["halves"] = [
        fit(t[a:b], x[a:b], edge)["D_1e-9_m2_s"][0] for a, b in ((0, h + 1), (h, len(t)))
    ]
    return out


def fit(t, x, edge):
    m = msd(x) * edge**2
    lag = t - t[0]
    use = (lag >= LAGS_PS[0]) & (lag <= LAGS_PS[1])
    groups = np.array_split(np.arange(m.shape[1]), GROUPS)
    d = [np.polyfit(lag[use], m[use][:, g].mean(axis=1), 1)[0] / 6 * 1e3 for g in groups]
    curve = m[use].mean(axis=1)
    return {
        "D_1e-9_m2_s": [
            float(np.polyfit(lag[use], curve, 1)[0] / 6 * 1e3),
            float(np.std(d, ddof=1) / np.sqrt(GROUPS)),
        ],
        "loglog_slope": float(np.polyfit(np.log(lag[use]), np.log(curve), 1)[0]),
        "frames": len(t),
    }


def slope(points):
    """Slope of ln D against dHvap through the reference (first point), weighted; errors of D of both sides."""
    (h0, d0, e0), *rest = points
    x = np.array([h - h0 for h, _, _ in rest])
    y = np.array([np.log(d / d0) for _, d, _ in rest])
    # covariance: the reference's error is common to all ratios
    cov = np.diag([(e / d) ** 2 for _, d, e in rest]) + (e0 / d0) ** 2
    w = np.linalg.inv(cov)
    s = float(x @ w @ y / (x @ w @ x))
    r = y - s * x
    return {
        "slope": s,
        "se": float((x @ w @ x) ** -0.5),
        "chi2": float(r @ w @ r),
        "dof": len(x) - 1,
    }


def main():
    root, runs, checkout = (Path(a) for a in sys.argv[1:4])
    path = checkout / "studies/2026-12-31_cohesion-step2/analyze.py"
    spec = importlib.util.spec_from_file_location("step2", path)
    step2 = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(step2)
    a = json.loads((root / "studies/2026-12-07_sc7-step1a/result/step1a.json").read_text())[
        "points"
    ]
    solved = json.loads((root / "studies/2026-12-07_sc7-step1a/result/solve.json").read_text())
    (b,) = (p for p in solved["points_used"] if p["s_sigma"] == 0.98)
    out = {"EMC": {}, "DMC": {}, "EC": {}}
    for name, label, p, folder in (
        ("e100", "M1", a["e100"], "2026-12-07_sc7-step1a/runs/emc_e100"),
        ("e085", "LJ depth x 0.85", a["e085"], "2026-12-07_sc7-step1a/runs/emc_e085"),
        ("e070", "LJ depth x 0.70", a["e070"], "2026-12-07_sc7-step1a/runs/emc_e070"),
        ("1b", "LJ depth x 0.751, sigma x 0.98", b, "2026-12-07_sc7-step1b/runs/emc_1b"),
    ):
        row = {"change": label, "rho_g_cm3": p["rho_g_cm3"], "dHvap": p["dh_vap_kjmol"]}
        out["EMC"][name] = row | diffusion(root / "studies" / folder / "T25C/out/trajectory.h5")
    for species, arms in (("emc", ("b1", "b2")), ("dmc", ("m1", "b1", "b2")), ("ec", ("m0", "b1"))):
        for arm in arms:
            try:
                p = step2.md_point(runs, species, arm)
            except step2.NotFinished:
                out.setdefault("not_finished", []).append(f"{species}_{arm}")
                continue
            label = {
                "m1": "M1",
                "m0": "M0",
                "b1": "charges / 1.14",
                "b2": "R1's charges on M1's LJ",
            }[arm]
            row = {
                "change": label,
                "rho_g_cm3": p["rho_g_cm3"][0],
                "dHvap": p["dh_vap_md_kJ_mol"][0],
            }
            # EC was added after the others: 39 C, 1000 molecules, cut-off 1.1 nm, otherwise the same protocol
            study, t = ("-ec", 39) if species == "ec" else ("", 25)
            h5 = (
                runs
                / f"2026-12-31_cohesion-step2{study}/runs/{species}_{arm}/T{t}C/out/trajectory.h5"
            )
            out[species.upper()][arm] = row | diffusion(h5)
    fits = {}
    for species, ref, sets in (
        ("EMC", "e100", {"LJ": ("e085", "e070", "1b"), "charges": ("b1", "b2")}),
        ("DMC", "m1", {"charges": ("b1", "b2")}),
        ("EC", "m0", {"charges": ("b1",)}),
    ):
        rows = out[species]
        for r in rows.values():
            r["speed_up"] = r["D_1e-9_m2_s"][0] / rows[ref]["D_1e-9_m2_s"][0]
        for label, names in sets.items():
            pts = [(rows[n]["dHvap"], *rows[n]["D_1e-9_m2_s"]) for n in (ref, *names) if n in rows]
            fits[f"{species}, {label}"] = slope(pts)
    out["d_lnD_per_kJ_mol"] = fits
    # added after the first result: two arms of equal dHvap, compared without the reference
    b2, e085 = out["EMC"]["b2"], out["EMC"]["e085"]
    out["same_dHvap_b2_over_e085"] = {
        "D": b2["D_1e-9_m2_s"][0] / e085["D_1e-9_m2_s"][0],
        "D_halves": [a / b for a, b in zip(b2["halves"], e085["halves"], strict=True)],
        "dHvap": [b2["dHvap"], e085["dHvap"]],
        "rho_g_cm3": [b2["rho_g_cm3"], e085["rho_g_cm3"]],
    }
    (HERE / "arms_diffusion.json").write_text(json.dumps(out, indent=1) + "\n")
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
