"""V-1 analysis: Green–Kubo shear viscosity with the time-decomposition method, written before the runs.

    ucmd-analysis/.venv/bin/python studies/2026-11-28_v1-viscosity-gk/analyze.py [--transport FILE] [--out FILE]

For each system (EMC, M1) of README §3:

1. Every run's thermo table (pressure tensor every 4 fs, spec 0.1.1) after the first SKIP_PS is cut into segments of
   SEGMENT_PS. Per segment, the running Green–Kubo integral η_s(t) = V/(k_B T) ∫₀ᵗ ⟨P(0)P(t')⟩ dt' of the five
   independent traceless components (xy, xz, yz, (xx−yy)/2, (yy−zz)/2), averaged over the components, up to
   T_MAX_FRACTION of the segment (unbiased FFT estimator about the known zero mean, trapezoid).
2. Time-decomposition method (Zhang, Otani, Maginn, J. Chem. Theory Comput. 11, 3537 (2015)): η̄(t) the mean over
   segments, σ(t) their standard deviation; t_cut the first lag after T_MIN_PS where σ(t) > 0.4 η̄(t) (or the last
   lag); σ(t) ≈ A t^b fitted on [T_MIN_PS, t_cut]; η̄(t) fitted on [T_MIN_PS, t_cut] with weights t^(−b) by
   c₁(1 − e^(−t/τ₁)) + c₂(1 − e^(−t/τ₂)), c ≥ 0; η = c₁ + c₂.
3. Error: bootstrap over segments (N_BOOT resamples, the same t_cut and b), standard deviation of η.
4. Model-free check: η̄(t_cut/2) ± σ(t_cut/2)/√n.
5. Runs (#119, 2026-12-22): a run enters only if its molecule-centre temperature passed ADR 0020's check (§3a,
   condition 4). A run that fails it or cannot be checked (no trajectory, no velocities) is left out and listed in
   `excluded_runs`; `analyse_system(..., t_com_report_only=True)` is the opt-in for a study that only reports the check.

Then the T4 verdict (docs/research/trials/T4-slow-ions.md, 25 % margin) and, for M1, the Yeh–Hummer correction
ΔD = ξ k_B T/(6π η L) with L = V^(1/3) of the NVT box, and with `--transport` (D of Li⁺ and PF₆⁻ and κ from a run
at the same state point) the corrected D, κ_NE and κ/κ_NE. Units: mPa s, ps, nm, m²/s, S/m. Prints JSON.
"""

from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "ucmd-analysis" / "src"))
from ucmd_analysis import constants as c

SYSTEMS = {  # README §3a (amended 2026-11-29); references from docs/research/summary/literature.json (README §5)
    "emc": {"runs": ["emc_s1a", "emc_s2a", "emc_s3a"], "T_K": 298.15, "skip_ps": 50.0,
            "segment_ps": 125.0, "eta_ref_mPa_s": 0.65, "ref": "logan2018a21_eta_ec_emc_3_7 (pure EMC, 25 C)"},
    "m1": {"runs": ["m1_s1a", "m1_s2a", "m1_s3a", "m1_s1b", "m1_s2b", "m1_s3b"], "T_K": 293.15,
           "skip_ps": 100.0, "segment_ps": 450.0, "eta_ref_mPa_s": 3.05,
           "ref": "logan2018a21_eta_ec_emc_3_7 (1.0 mol/kg, 20 C)"},
}  # fmt: skip
# Lehnert's Arrhenius fit of Logan at 1.0 mol/kg (ledger lehnert2025_table_s8_eta_fit_logan): only to say how much η
# changes over the temperature difference between this study and V-2's runs (README §5), never to correct η.
LEHNERT_EA_J_MOL_1M = 16130.0
GAS_CONSTANT_J_MOL_K = c.BOLTZMANN_J_PER_K * c.AVOGADRO_PER_MOL
T_TOLERANCE_K = 0.5  # ADR 0020: T_com within 2 SE or 0.5 K of T0
T_MAX_FRACTION = 0.4
T_MIN_PS = 0.5  # below it the running integral oscillates with the bond vibrations
SIGMA_CUT = 0.4  # Zhang 2015
N_BOOT = 300
MARGIN = 0.25  # T4, approved 2026-11-27


def read_tensor(path: Path) -> tuple[np.ndarray, np.ndarray, float]:
    """(time_ps, shear (5, n) in bar, mean volume nm³) of a thermo table with the tensor columns."""
    with path.open() as fh:
        names = fh.readline().lstrip("# ").strip().split("\t")
    cols = ["time_ps", "volume_nm3"] + [f"pressure_{k}_bar" for k in ("xx", "yy", "zz", "xy", "xz", "yz")]
    rows = np.loadtxt(path, usecols=[names.index(k) for k in cols], ndmin=2)
    t, v, xx, yy, zz, xy, xz, yz = rows.T
    shear = np.stack([xy, xz, yz, 0.5 * (xx - yy), 0.5 * (yy - zz)])
    return t, shear, float(v.mean())


def running_eta(shear: np.ndarray, dt_ps: float, volume_nm3: float, temperature_K: float, n_lag: int) -> np.ndarray:
    """η(t) in mPa s at lags 0..n_lag−1 (mean of the components' autocorrelations).

    The components are not centred: their mean is zero by symmetry in an isotropic fluid at fixed volume, and
    subtracting a segment's own mean lowers every lag of the estimate by about Var(mean) ≈ 2σ²τ/T_segment, which
    integrated to t_cut is several per cent of η for the segments used here (test_analyze.py)."""
    n = shear.shape[1]
    f = np.fft.rfft(shear, n=2 * n, axis=1)
    acf = np.fft.irfft(f * f.conj(), n=2 * n, axis=1)[:, :n_lag].real.mean(axis=0) / (n - np.arange(n_lag))
    integral = np.concatenate([[0.0], np.cumsum(0.5 * (acf[1:] + acf[:-1]))]) * dt_ps * c.PS_IN_S * c.BAR_IN_PA**2
    return volume_nm3 * c.NM_IN_M**3 / (c.BOLTZMANN_J_PER_K * temperature_K) * integral * 1e3


def segments(t: np.ndarray, shear: np.ndarray, skip_ps: float, segment_ps: float):
    """Consecutive segments of SEGMENT_PS after the skip (a shorter rest is dropped)."""
    dt = float(np.median(np.diff(t)))
    start = int(np.searchsorted(t, t[0] + skip_ps))
    per = round(segment_ps / dt)
    out = []
    while start + per <= shear.shape[1]:
        out.append(shear[:, start : start + per])
        start += per
    return dt, out


def fit_power(t: np.ndarray, y: np.ndarray) -> tuple[float, float]:
    """y ≈ A t^b by least squares in log-log; (A, b)."""
    ok = (t > 0) & (y > 0)
    b, log_a = np.polyfit(np.log(t[ok]), np.log(y[ok]), 1)
    return float(np.exp(log_a)), float(b)


def fit_double_exp(t: np.ndarray, y: np.ndarray, w: np.ndarray) -> dict:
    """Weighted least squares of c1(1−e^(−t/τ1)) + c2(1−e^(−t/τ2)), c ≥ 0, τ1 ≤ τ2 ≤ t_cut on log grids (the model is
    linear in c for fixed τ). Returns c1, c2, τ1, τ2 and η∞ = c1 + c2."""
    taus = np.geomspace(max(t[0], 1e-3) / 3.0, t[-1], 70)  # a time beyond the window is not determined
    sw = np.sqrt(w)
    best = None
    for i, t1 in enumerate(taus):
        e1 = 1.0 - np.exp(-t / t1)
        for t2 in taus[i:]:
            e2 = 1.0 - np.exp(-t / t2)
            a = np.stack([e1, e2], axis=1) * sw[:, None]
            coef, *_ = np.linalg.lstsq(a, y * sw, rcond=None)
            if (coef < 0).any():  # the best fit with one term then
                cands = []
                for e in (e1, e2):
                    ci = max(0.0, float((e * sw) @ (y * sw) / ((e * sw) @ (e * sw))))
                    cands.append((ci, e))
                coef = np.array([cands[0][0], 0.0]) if (
                    np.sum(w * (y - cands[0][0] * cands[0][1]) ** 2) <= np.sum(w * (y - cands[1][0] * cands[1][1]) ** 2)
                ) else np.array([0.0, cands[1][0]])  # fmt: skip
            r = float(np.sum(w * (y - coef[0] * e1 - coef[1] * e2) ** 2))
            if best is None or r < best[0]:
                best = (r, coef, t1, t2)
    _, coef, t1, t2 = best
    return {"c1": float(coef[0]), "c2": float(coef[1]), "tau1_ps": float(t1), "tau2_ps": float(t2),
            "eta": float(coef[0] + coef[1])}  # fmt: skip


def tdm(curves: np.ndarray, lags: np.ndarray, rng: np.random.Generator | None = None, n_boot: int = N_BOOT) -> dict:
    """The time-decomposition method on running integrals `curves` (n_segments, n_lag)."""
    n = curves.shape[0]
    mean = curves.mean(axis=0)
    sd = curves.std(axis=0, ddof=1)
    after = np.nonzero((lags > 1.0) & (sd > SIGMA_CUT * np.abs(mean)))[0]
    i_cut = int(after[0]) if after.size else len(lags) - 1
    t_cut = float(lags[i_cut])
    sel = (lags >= T_MIN_PS) & (lags <= t_cut)
    # the fit on a log-spaced subset of lags (a few hundred points carry the shape)
    idx = np.unique(np.geomspace(np.argmax(sel), i_cut, 300).astype(int))
    t, _ = lags[idx], None
    _, b = fit_power(t, sd[idx])
    w = t ** (-b)
    fit = fit_double_exp(t, mean[idx], w)
    boot = []
    rng = rng or np.random.default_rng(20261128)
    for _ in range(n_boot):
        pick = rng.integers(0, n, n)
        boot.append(fit_double_exp(t, curves[pick][:, idx].mean(axis=0), w)["eta"])
    half = int(np.searchsorted(lags, t_cut / 2))
    return {"eta_mPa_s": fit["eta"], "eta_sd_mPa_s": float(np.std(boot, ddof=1)), "fit": fit, "t_cut_ps": t_cut,
            "b": b, "segments": n, "plateau_check_mPa_s": float(mean[half]),
            "plateau_check_sem_mPa_s": float(sd[half] / math.sqrt(n)), "plateau_check_lag_ps": float(lags[half])}  # fmt: skip


def yeh_hummer_dd(eta_mPa_s: float, L_nm: float, T_K: float) -> float:
    """ΔD = ξ k_B T / (6π η L) in m²/s (Yeh & Hummer 2004, cubic box)."""
    return c.YEH_HUMMER_XI_CUBIC * c.BOLTZMANN_J_PER_K * T_K / (6 * math.pi * eta_mPa_s * 1e-3 * L_nm * c.NM_IN_M)


def kappa_ne(pairs_per_m3: float, d_cat: float, d_an: float, T_K: float) -> float:
    """S/m, formal charges ±1."""
    return c.ELEMENTARY_CHARGE_C**2 * pairs_per_m3 * (d_cat + d_an) / (c.BOLTZMANN_J_PER_K * T_K)


def verdict(eta_emc: float, eta_m1: float) -> str:
    """T4 decision rule (trials/T4-slow-ions.md), with the reference values of SYSTEMS."""
    hi_e = eta_emc > (1 + MARGIN) * SYSTEMS["emc"]["eta_ref_mPa_s"]
    hi_m = eta_m1 > (1 + MARGIN) * SYSTEMS["m1"]["eta_ref_mPa_s"]
    if hi_e and hi_m:
        return "rule 1: both more than 25 % above experiment -> cause (a), solvent too viscous; next M2"
    if not hi_e and not hi_m:
        return "rule 2: both within 25 % -> cause (b), Li+ binding; next M3"
    if not hi_e and hi_m:
        return "rule 3: EMC right, 1 M too high -> the excess comes from the ions; cause (b), M3 first"
    return "outside the rule: EMC too viscous but the 1 M box not (report to the author)"


def com_temperature(traj: Path, skip_ps: float) -> tuple[float, float] | None:
    """Mean temperature of the molecule centres (3 N_mol − 3 degrees of freedom) from the stored velocities, and its
    standard error over ten blocks of frames (ADR 0020's check). None without velocities."""
    import h5py

    with h5py.File(traj, "r") as fh:
        if "velocity" not in fh["particles/all"]:
            return None
        t = fh["particles/all/velocity/time"][()]
        v = fh["particles/all/velocity/value"]
        m = fh["particles/all/mass"][()]
        mol = fh["particles/all/molecule_index"][()]
        n_mol = int(mol.max()) + 1
        mass = np.bincount(mol, weights=m, minlength=n_mol)
        temps = []
        for k in np.nonzero(t >= t[0] + skip_ps)[0]:
            vk = v[k].astype(np.float64)
            p = np.stack([np.bincount(mol, weights=m * vk[:, a], minlength=n_mol) for a in range(3)], axis=1)
            kin = 0.5 * float((p * p / mass[:, None]).sum())  # kJ/mol (amu nm²/ps²)
            temps.append(2.0 * kin / ((3 * n_mol - 3) * c.BOLTZMANN_KJMOL_PER_K))
    if len(temps) < 10:
        return None
    blocks = [float(np.mean(b)) for b in np.array_split(np.array(temps), 10)]
    return float(np.mean(temps)), float(np.std(blocks, ddof=1) / math.sqrt(len(blocks)))


def t_com_check(traj: Path, T_K: float, skip_ps: float) -> dict:
    """ADR 0020's check of one run: T_com within 2 SE or T_TOLERANCE_K of T_K. A run without a trajectory, without
    velocities or with fewer than ten velocity frames after the skip is not checked, and that is not a pass."""
    tc = com_temperature(traj, skip_ps) if traj.is_file() else None
    if tc is None:
        why = "no trajectory.h5" if not traj.is_file() else "no velocities, or fewer than ten frames after the skip"
        return {"T_com_K": None, "se_K": None, "ok": False, "reason": f"T_com not checked ({why})"}
    out = {"T_com_K": tc[0], "se_K": tc[1], "ok": abs(tc[0] - T_K) <= max(2 * tc[1], T_TOLERANCE_K)}
    if not out["ok"]:
        out["reason"] = (f"T_com {tc[0]:.3f} ± {tc[1]:.3f} K is {tc[0] - T_K:+.3f} K from T0 = {T_K} K, outside "
                         f"max(2 SE, {T_TOLERANCE_K} K)")  # fmt: skip
    return out


def analyse_system(name: str, runs_dir: Path, *, t_com_report_only: bool = False) -> dict:
    """The analysis of README §2 over the runs of SYSTEMS[name].

    A run enters only if ADR 0020's T_com check passed (#119): a run that fails it, or cannot be checked, is left out,
    listed in `excluded_runs` with the reason and named on stderr. `t_com_report_only=True` is the explicit opt-in for
    a study whose README only reports the check: every run with a thermo table then enters, and `T_com` says which
    failed. `T_com` lists the check of every run with a thermo table either way."""
    s = SYSTEMS[name]
    curves, vols, analysed = [], [], 0.0
    t_com, excluded, used = [], [], []
    lags = None
    for run in s["runs"]:
        thermo = runs_dir / run / "out" / "thermo.tsv"
        if not thermo.is_file():
            excluded.append({"run": run, "reason": "no thermo.tsv"})
            continue
        check = {"run": run, **t_com_check(runs_dir / run / "out" / "trajectory.h5", s["T_K"], s["skip_ps"])}
        t_com.append(check)
        if not check["ok"] and not t_com_report_only:
            excluded.append({"run": run, "reason": check["reason"]})
            continue
        t, shear, vol = read_tensor(thermo)
        dt, segs = segments(t, shear, s["skip_ps"], s["segment_ps"])
        n_lag = int(T_MAX_FRACTION * s["segment_ps"] / dt) + 1
        lags = np.arange(n_lag) * dt
        for seg in segs:
            curves.append(running_eta(seg, dt, vol, s["T_K"], n_lag))
        vols.append(vol)
        used.append(run)
        analysed += len(segs) * s["segment_ps"]
    rule = ("report only (opt-in): every run with a thermo table enters; T_com lists ADR 0020's check" if t_com_report_only
            else "a run that fails ADR 0020's T_com check, or has none, is left out (excluded_runs)")  # fmt: skip
    for e in excluded:
        print(f"analyse_system {name}: run {e['run']} left out: {e['reason']}", file=sys.stderr)
    if len(curves) < 3:
        return {"system": name, "missing": f"fewer than three segments ({len(curves)} from runs {used})",
                "T_com": t_com, "excluded_runs": excluded, "t_com_rule": rule}  # fmt: skip
    out = tdm(np.array(curves), lags)
    L = float(np.mean(vols)) ** (1 / 3)
    out.update(system=name, T_K=s["T_K"], runs=len(vols), runs_used=used, analysed_ps=analysed, L_nm=L,
               eta_ref_mPa_s=s["eta_ref_mPa_s"], reference=s["ref"],
               ratio_to_reference=out["eta_mPa_s"] / s["eta_ref_mPa_s"],
               yeh_hummer_dD_m2_s=yeh_hummer_dd(out["eta_mPa_s"], L, s["T_K"]), T_com=t_com,
               excluded_runs=excluded, t_com_rule=rule,
               lower_bound=out["fit"]["tau2_ps"] >= 0.999 * out["t_cut_ps"])  # fmt: skip
    return out


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--runs", type=Path, default=HERE / "runs")
    ap.add_argument("--transport", type=Path, help="JSON: D_li_m2_s, D_pf6_m2_s, kappa_S_m, pairs_per_m3, source")
    ap.add_argument("--out", type=Path)
    a = ap.parse_args()
    res = {name: analyse_system(name, a.runs) for name in SYSTEMS}
    if all("eta_mPa_s" in res[k] for k in SYSTEMS):
        res["t4_verdict"] = verdict(res["emc"]["eta_mPa_s"], res["m1"]["eta_mPa_s"])
    if "eta_mPa_s" in res["m1"]:
        # V-2's runs (and T2's) hold the on-step kinetic energy at T0, so their slow modes are warmer (ADR 0020)
        pred = json.loads((HERE.parents[0] / "2026-11-28_v3-thermo-consistency/prediction.json").read_text())
        dt = pred["1M"]["1fs"]["T_slow_minus_T_onstep_K (NHC, NVE)"]
        t0 = SYSTEMS["m1"]["T_K"]
        factor = math.exp(LEHNERT_EA_J_MOL_1M / GAS_CONSTANT_J_MOL_K * (1 / (t0 + dt) - 1 / t0))
        res["m1"]["v2_state"] = {"slow_mode_excess_K": dt, "arrhenius_factor_eta": factor,
                                 "note": "eta at V-2's slow-mode temperature would be about this factor times eta "
                                 "(Lehnert's Ea at 1.0 m); the 0.3 % larger volume of V-2 is not included"}  # fmt: skip
    if a.transport and "eta_mPa_s" in res["m1"]:
        tr = json.loads(a.transport.read_text())
        m1 = res["m1"]
        dd = m1["yeh_hummer_dD_m2_s"]
        k_ne = kappa_ne(tr["pairs_per_m3"], tr["D_li_m2_s"], tr["D_pf6_m2_s"], m1["T_K"])
        k_ne_c = kappa_ne(tr["pairs_per_m3"], tr["D_li_m2_s"] + dd, tr["D_pf6_m2_s"] + dd, m1["T_K"])
        res["corrected"] = {"source": tr.get("source", "?"), "D_li_m2_s": tr["D_li_m2_s"] + dd,
                            "D_pf6_m2_s": tr["D_pf6_m2_s"] + dd, "kappa_NE_S_m": k_ne,
                            "kappa_NE_corrected_S_m": k_ne_c,
                            "kappa_over_kappa_NE": tr["kappa_S_m"] / k_ne if "kappa_S_m" in tr else None,
                            "kappa_over_kappa_NE_corrected": tr["kappa_S_m"] / k_ne_c if "kappa_S_m" in tr else None}  # fmt: skip
    text = json.dumps(res, indent=1)
    if a.out:
        a.out.write_text(text + "\n")
    print(text)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
