"""Analysis of the M1 control on set A1 (README.md §4): one result.json for the five temperatures.

    ucmd-analysis/.venv/bin/python studies/2026-12-21_gruber-m1-control-A1/analyze.py [--data DIR] [--out FILE]
                                                                                      [--cache DIR] [--jobs 2]

--data   the folder with this study's runs/ and packages/ (default: this folder, where it is linked to the run data)
--cache  keep the numbers of each run and each viscosity here; a second call skips what is there. An interrupted
         analysis goes on from it. Default: a temporary folder.

What it does, with the settings fixed in README §4 and docs/design/gruber-campaign.md §6:

- density: NPT, mean volume after 1 ns (the last 2 ns); masses from the system package; error over the replicas.
- per NVT run, after 0.5 ns: `ucmd_analysis` transport (five blocks, fit over 0.1-0.5 of a block), the log-log slope β
  of the MSD over the same window, Stefan-Maxwell (solvents merged, and all species), the Li-PF6 contact clusters, and
  V-1's T_com check (ADR 0020). Errors over the three replicas.
- viscosity: `analyse_system` of the V-1 study, unchanged. Its error is a bootstrap over segments. README §4 asks for
  errors over the replicas, so that one is given too: the same fit (same window and weights) on each replica's segments.
- Đ_ij: the replicas' Onsager matrices are averaged and mapped once, with a bootstrap over the replicas (design §6.6),
  by the functions of 2026-12-03_gruber-vc-nvt-25C/pool_stefan_maxwell.py.

Transport counts as reported only where β ≥ 0.9 for both ions; every value is written, with that flag.
"""

from __future__ import annotations

import argparse
import hashlib
import importlib.util
import itertools
import json
import math
import os
import re
import subprocess
import sys
import tempfile
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import ucmd_analysis
from ucmd_analysis import constants as c
from ucmd_analysis import gruber
from ucmd_analysis.association import clusters_with_blocks, contacts
from ucmd_analysis.io import Trajectory, read_h5md, system_from_json
from ucmd_analysis.stefan_maxwell import stefan_maxwell
from ucmd_analysis.structure import first_minimum, rdf
from ucmd_analysis.transport import FitWindow, barycentric, beta, blocks, self_msd, transport
from ucmd_analysis.uncertainty import mean_sem

HERE = Path(__file__).absolute().parent  # the path below studies/, also where the folder is a link to the run data
STUDIES = HERE.parent


def _load(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


V1 = STUDIES / "2026-11-28_v1-viscosity-gk" / "analyze.py"
POOL = STUDIES / "2026-12-03_gruber-vc-nvt-25C" / "pool_stefan_maxwell.py"
STRUCTURE = STUDIES / "2026-12-03_gruber-vc-nvt-25C" / "analyze_structure.py"
v1 = _load("v1_viscosity", V1)
pool = _load("pool_stefan_maxwell", POOL)
LI_P_SEARCH_NM = _load("analyze_structure", STRUCTURE).SEARCH_MAX_NM["PF6:P"]  # delegated-2026-12-08-gruber G4

# label: (T0 in K, Green-Kubo segment in ps); design §6.3
POINTS = {
    "45": (318.15, 300.0),
    "25": (298.15, 300.0),
    "10": (283.15, 300.0),
    "-5": (268.15, 600.0),
    "-20": (253.15, 600.0),
}
REPLICAS = (1, 2, 3)
C_NOMINAL = 1.0  # mol/L
NPT_SKIP_PS, NVT_SKIP_PS, GK_SKIP_PS = 1000.0, 500.0, 100.0
BLOCKS = 5
WINDOW = FitWindow()  # 0.1-0.5 of a block
BETA_LAGS = 6  # log-spaced lags of the slope β
BETA_MIN = 0.9  # README §4
STRUCTURE_STRIDE = 10
IONS, SOLVENTS = ("Li", "PF6"), ("EC", "DMC", "EMC", "VC")
ARRHENIUS = ("10", "25", "45")  # band G5
N_BOOT = 4000
LEDGER = STUDIES.parent / "docs/research/summary/literature.json"
# design §7: half widths relative to the reference. They judge R1; for M1 they are only shown.
BANDS = {"G1_rho": 0.01, "G2_alpha_P": 0.15, "G3_eta": 0.20, "G4_sigma": 0.15, "G5_Ea_eta": 0.15, "G6_walden": 0.15}
# The older M1 box, 1 M, 25 °C (12,975 atoms, 1.030 mol/L; six 20 ns NVT segments): values as in design §2.1; D of the
# solvents, t₊ in the solvent frame and more digits from the same runs' result files (local);
# η: 2026-12-16_gruber-vc-viscosity-gk-T §5 (bootstrap error).
OLD_BOX_25 = {
    "rho_g_cm3": (1.2298, 0.0003),
    "sigma_mS_cm": (5.449, 0.711),
    "sigma_NE_mS_cm": (6.731, 0.147),
    "D_Li_1e-10_m2_s": (0.673, 0.017),
    "D_PF6_1e-10_m2_s": (1.068, 0.024),
    "D_EC_1e-10_m2_s": (1.767, 0.018),
    "D_DMC_1e-10_m2_s": (1.280, 0.012),
    "D_EMC_1e-10_m2_s": (1.204, 0.018),
    "eta_mPa_s": (7.2, 1.4),
    "free_Li_fraction": (0.846, 0.003),
    "t_plus_COM": (0.558, 0.188),
    "t_plus_SOL": (0.501, 0.215),
}


def tag(t: str) -> str:
    return "T" + t.replace("-", "m")


def stat(values) -> dict:
    """Mean and standard error over independent values (the replicas), with the values."""
    mean, sem = mean_sem(values)
    return {"mean": mean, "se": sem, "replicas": [float(v) for v in values]}


def reading(value: float, se: float, half: float) -> str:
    """Band 1 ± half on a ratio, words of design §7: undecided if ± 2 SE contains a band edge."""
    if any(abs(value - edge) <= 2 * se for edge in (1 - half, 1 + half)):
        return "undecided at 2 sigma"
    return "inside" if abs(value - 1) < half else "outside"


def loglog_slope(traj: Trajectory, species: str) -> dict:
    """β = d ln MSD / d ln t of the block-averaged MSD over the fit window: a straight line through BETA_LAGS log-spaced
    lags, and the smallest local slope between neighbouring ones."""
    com = barycentric(traj, traj.system.species[species])
    msd = np.mean([self_msd(com[b]) for b in blocks(len(traj), BLOCKS)], axis=0)
    lags = np.arange(len(msd)) * float(traj.times_ps[1] - traj.times_ps[0])
    i = np.unique(np.geomspace(WINDOW.start * len(msd), WINDOW.stop * len(msd), BETA_LAGS).astype(int))
    k = np.r_[0, i]
    return {
        "beta": float(np.polyfit(np.log(lags[i]), np.log(msd[i]), 1)[0]),
        "beta_min_local": float(np.min(beta(lags[k], msd[k]))),
        "window_ps": [round(float(lags[i[0]]), 3), round(float(lags[i[-1]]), 3)],
    }


def ion_pairs(traj: Trajectory) -> dict:
    """Contact clusters of Li and PF6 (design §6.8): the cutoff is the first minimum of g(Li-P) at r ≤ 0.55 nm.
    A solvent-separated Li has no contact, but a P before the second minimum (the one after the highest peak)."""
    s, x, h = traj.system, traj.positions_nm[::STRUCTURE_STRIDE], traj.boxes_nm[::STRUCTURE_STRIDE]
    li, p = s.atoms_where("Li", "Li"), s.atoms_where("PF6", "P")
    r, g = rdf(x, h, li, p, r_max_nm=1.0, bins=200)
    near = r <= LI_P_SEARCH_NM
    r1, r2 = first_minimum(r[near], g[near]), first_minimum(r, g)
    contact = contacts(x, h, li, p, r1)
    out = clusters_with_blocks(contact, BLOCKS)
    paired = contact.any(axis=2)
    separated = ~paired & contacts(x, h, li, p, r2).any(axis=2)
    return {
        "r_cut_nm": r1,
        "r_second_minimum_nm": r2,
        "frames": len(x),
        "free_Li_fraction": out["free_cation_fraction"]["mean"],
        "Li_in_charged_clusters": out["cations_in_charged_clusters"]["mean"],
        "solvent_separated_Li_fraction": float(separated.mean()),
    }


def nvt_run(path: Path, t0: float) -> dict:
    """Everything of one NVT run."""
    traj = read_h5md(path, start=round(NVT_SKIP_PS / 2.0))
    if abs(float(traj.times_ps[0]) - NVT_SKIP_PS) > 1e-3:
        raise ValueError(
            f"{path.parent.parent.name}: the first frame used is at {traj.times_ps[0]} ps, not {NVT_SKIP_PS}"
        )
    out = {
        "transport": transport(traj, t0, *IONS, n_blocks=BLOCKS, window=WINDOW),
        "slope": {s: loglog_slope(traj, s) for s in IONS},
        "counts": {n: traj.system.species[n].count for n in (*IONS, *SOLVENTS)},
        "volume_nm3": float(traj.volumes_nm3().mean()),
        "ion_pairs": ion_pairs(traj),
    }
    for key, merge in (("sm3", {"solvent": list(SOLVENTS)}), ("sm6", None)):
        out[key] = stefan_maxwell(traj, t0, merge=merge, n_blocks=BLOCKS, window=WINDOW)
    del traj
    return out | {"T_com": v1.t_com_check(path, t0, NVT_SKIP_PS)}


def thermo(path: Path) -> dict[str, np.ndarray]:
    with path.open() as fh:
        names = fh.readline().lstrip("# ").strip().split("\t")
    rows = np.loadtxt(path, ndmin=2)
    return {k: rows[:, i] for i, k in enumerate(names)}


def density(data: Path, t: str) -> dict:
    """ρ(1 atm) from the NPT runs and ⟨P⟩ of the NVT runs at that volume."""
    rho, press = [], []
    for r in REPLICAS:
        name = f"{tag(t)}_s{r}"
        mass = system_from_json(
            json.loads((data / f"packages/nvt/{name}.ucsys/system.json").read_text())
        ).total_mass_amu()
        npt = thermo(data / f"runs/npt/{name}/out/thermo.tsv")
        volume = float(npt["volume_nm3"][npt["time_ps"] > NPT_SKIP_PS].mean())
        rho.append(mass * c.AMU_IN_G / (volume * c.NM3_IN_CM3))
        nvt = thermo(data / f"runs/nvt/{name}/out/thermo.tsv")
        press.append(float(nvt["pressure_bar"][nvt["time_ps"] > NVT_SKIP_PS].mean()))
    return {"rho_g_cm3": stat(rho), "P_nvt_bar": stat(press)}


def fit_like(tdm: dict, curves: np.ndarray, lags: np.ndarray) -> float:
    """V-1's fit of the mean of `curves` on the lags and with the weights of the pooled analysis `tdm`."""
    i_cut = int(np.searchsorted(lags, tdm["t_cut_ps"] - 1e-9))
    idx = np.unique(np.geomspace(int(np.argmax(lags >= v1.T_MIN_PS)), i_cut, 300).astype(int))
    return v1.fit_double_exp(lags[idx], curves[:, idx].mean(axis=0), lags[idx] ** (-tdm["b"]))["eta"]


def viscosity(data: Path, t: str) -> dict:
    t0, segment = POINTS[t]
    runs = [f"{tag(t)}_s{r}{p}" for r in REPLICAS for p in "ab"]
    v1.SYSTEMS[t] = {
        "runs": runs,
        "T_K": t0,
        "skip_ps": GK_SKIP_PS,
        "segment_ps": segment,
        "eta_ref_mPa_s": measured(t)["eta_mPa_s"],
        "ref": "gruber2026_si1_eta_rho_grid",
    }
    res = v1.analyse_system(t, data / "runs/gk")
    curves: dict[str, np.ndarray] = {}
    for run in res["runs_used"]:
        time, shear, volume = v1.read_tensor(data / "runs/gk" / run / "out/thermo.tsv")
        dt, parts = v1.segments(time, shear, GK_SKIP_PS, segment)
        if not np.allclose(np.diff(time), dt, atol=2e-6):  # a run continued from a checkpoint must have no gap
            raise ValueError(f"{run}: the thermo rows are not evenly spaced")
        n_lag = int(v1.T_MAX_FRACTION * segment / dt) + 1
        lags = np.arange(n_lag) * dt
        curves[run] = np.array([v1.running_eta(x, dt, volume, t0, n_lag) for x in parts])
    every = np.concatenate(list(curves.values()))
    if not math.isclose(fit_like(res, every, lags), res["eta_mPa_s"], rel_tol=1e-9):
        raise AssertionError("the second pass does not reproduce analyse_system")
    by_replica = [
        fit_like(res, np.concatenate([v for k, v in curves.items() if f"_s{r}" in k]), lags) for r in REPLICAS
    ]
    without = {}
    for run in curves:  # V-1's whole rule again, window included, with one run less
        d = v1.tdm(np.concatenate([v for k, v in curves.items() if k != run]), lags, n_boot=2)
        without[run] = {
            "eta_mPa_s": d["eta_mPa_s"],
            "tau2_ps": d["fit"]["tau2_ps"],
            "t_cut_ps": d["t_cut_ps"],
            "lower_bound": d["fit"]["tau2_ps"] >= 0.999 * d["t_cut_ps"],
        }
    return res | {"by_replica_mPa_s": stat(by_replica), "one_run_left_out": without, "segment_ps": segment}


def friction(runs: list[dict], key: str, temperature: float) -> dict:
    """1/Đ_ij from the mean of the replicas' L, with the bootstrap over the replicas (design §6.6)."""
    meta = runs[0][key]["_meta"]
    names, masses, merged = meta["species"], np.array(meta["masses_amu"]), meta["merged"] or {}
    counts = np.array([sum(runs[0]["counts"][m] for m in merged.get(s, [s])) for s in names], dtype=float)
    conc = counts / (np.mean([r["volume_nm3"] for r in runs]) * c.NM_IN_M**3)
    kt = c.BOLTZMANN_J_PER_K * temperature
    lmats = np.array([pool.lmatrix(r[key], names) for r in runs])
    central = 1.0 / pool.dmap(lmats.mean(axis=0), conc, masses, kt)
    rng = np.random.default_rng(20261231)
    picks = rng.integers(0, len(lmats), (N_BOOT, len(lmats)))
    boot = np.array([1.0 / pool.dmap(lmats[p].mean(axis=0), conc, masses, kt) for p in picks])
    out = {}
    for i, j in itertools.combinations(range(len(names)), 2):
        lo, mid, hi = np.percentile(boot[:, i, j], [16, 50, 84]) * 1e-9
        inv, se = central[i, j] * 1e-9, float(boot[:, i, j].std(ddof=1)) * 1e-9
        pair = {
            "inv_D_1e9_s_m2": inv,
            "median": mid,
            "p16_p84": [lo, hi],
            "se": se,
            "resolved": bool(abs(inv) > 2 * se),
        }
        if pair["resolved"]:
            pair["D_1e-10_m2_s"] = 10.0 / inv
        out[f"{names[i]}-{names[j]}"] = pair
    return out


def measured(t: str) -> dict:
    """Gruber SI1 at 1 M from the ledger; None where a temperature was not measured."""
    doc = json.loads(LEDGER.read_text())
    doc = doc.get("entries", doc)
    er, sig = doc["gruber2026_si1_eta_rho_grid"]["value"], doc["gruber2026_si1_sigma_grid"]["value"]
    k = er["c_mol_L"].index(C_NOMINAL)
    return {
        "rho_g_cm3": er["rho_g_cm3"][t][k],
        "eta_mPa_s": er["eta_mPas"][t][k],
        "sigma_mS_cm": sig["sigma_mS_cm"][t][sig["c_mol_L"].index(C_NOMINAL)],
    }


def activation(values: list[float], errors: list[float] | None = None) -> tuple[float, float]:
    """|E_a| in kJ/mol and its error from ln y against 1/T over ARRHENIUS, weighted if errors are given."""
    x = np.array([1.0 / POINTS[t][0] for t in ARRHENIUS])
    y = np.array(values)
    w = np.ones(len(x)) if errors is None else y / np.array(errors)
    a = np.stack([x, np.ones_like(x)], axis=1) * w[:, None]
    cov = np.linalg.inv(a.T @ a)
    gas = c.BOLTZMANN_KJMOL_PER_K
    return abs(float((cov @ a.T @ (np.log(y) * w))[0])) * gas, math.sqrt(cov[0, 0]) * gas


def point(t: str, runs: list[dict], rho: dict, eta: dict) -> dict:
    """One temperature: values, validity and the ratios to the measured ones."""
    t0 = POINTS[t][0]
    ref = measured(t)
    tr = [r["transport"] for r in runs]

    def over(key: str, factor: float = 1.0) -> dict:
        return stat([r[key]["mean"] * factor for r in tr])

    slopes = {s: stat([r["slope"][s]["beta"] for r in runs]) for s in IONS}
    for s in IONS:
        slopes[s]["min_local"] = min(r["slope"][s]["beta_min_local"] for r in runs)
    sigma = over("kappa_S_per_m", 10.0)
    e, e_sd = eta["eta_mPa_s"], eta["eta_sd_mPa_s"]
    walden = gruber.walden_consistency(C_NOMINAL, e, rho["rho_g_cm3"]["mean"], sigma["mean"])[
        "ratio_sigma_md_over_dcw"
    ][0]
    alpha = gruber.GRUBER_TABLE_I["dcw"]["alpha"]
    walden_se = walden * math.hypot(sigma["se"] / sigma["mean"], alpha * e_sd / e)
    pairs = {k: stat([r["ion_pairs"][k] for r in runs]) for k in runs[0]["ion_pairs"] if k != "frames"}
    molar = runs[0]["counts"]["Li"] / (
        np.mean([r["volume_nm3"] for r in runs]) * c.NM3_IN_CM3 * 1e-3 * c.AVOGADRO_PER_MOL
    )
    pairs["K_a_MD_L_mol"] = stat(
        [float(gruber.ka_from_alpha_diss(r["ion_pairs"]["free_Li_fraction"], C_NOMINAL)) for r in runs]
    )
    r_eta, r_sigma = (
        (e / ref["eta_mPa_s"], e_sd / ref["eta_mPa_s"]),
        (sigma["mean"] / ref["sigma_mS_cm"], sigma["se"] / ref["sigma_mS_cm"]),
    )
    r_rho = (rho["rho_g_cm3"]["mean"] / ref["rho_g_cm3"], rho["rho_g_cm3"]["se"] / ref["rho_g_cm3"])
    diffusive = all(slopes[s]["mean"] >= BETA_MIN for s in IONS)
    out = {
        "T_K": t0,
        "c_simulated_mol_L": float(molar),
        **rho,
        "eta": {
            k: eta[k]
            for k in (
                "eta_mPa_s",
                "eta_sd_mPa_s",
                "by_replica_mPa_s",
                "lower_bound",
                "t_cut_ps",
                "segments",
                "segment_ps",
                "plateau_check_mPa_s",
                "plateau_check_sem_mPa_s",
                "plateau_check_lag_ps",
                "runs_used",
                "excluded_runs",
                "T_com",
                "one_run_left_out",
            )
        }
        | {"tau2_ps": eta["fit"]["tau2_ps"]},
        "beta": slopes,
        "beta_window_ps": runs[0]["slope"]["Li"]["window_ps"],
        "T_com_nvt": [r["T_com"] for r in runs],
        "transport_reported": diffusive,
        "transport": {
            "sigma_mS_cm": sigma,
            "sigma_NE_mS_cm": over("kappa_NE_S_per_m", 10.0),
            "ionicity": over("ionicity"),
            "t_plus_COM": over("t_plus_COM"),
            "t_plus_SOL": over("t_plus_SOL"),
            "D_1e-10_m2_s": {s: over(f"D_{s}_m2_per_s", 1e10) for s in (*IONS, *SOLVENTS)},
            "yeh_hummer_dD_1e-10_m2_s": eta["yeh_hummer_dD_m2_s"] * 1e10,
            "friction_solvent_merged": friction(runs, "sm3", t0),
            "friction_all_species": friction(runs, "sm6", t0),
        },
        "ion_pairs": pairs,
        "measured": ref,
        "ratio_to_measured": {"rho": r_rho, "eta": r_eta, "sigma": r_sigma, "walden": (walden, walden_se)},
        "bands_shown_only": {
            "G1_rho": reading(*r_rho, BANDS["G1_rho"]),
            "G3_eta": reading(*r_eta, BANDS["G3_eta"]),
            "G8_P_within_2_SE_of_1_bar": abs(rho["P_nvt_bar"]["mean"] - 1.0) <= 2 * rho["P_nvt_bar"]["se"],
        },
    }
    if diffusive:
        out["bands_shown_only"] |= {
            "G4_sigma": reading(*r_sigma, BANDS["G4_sigma"]),
            "G6_walden": reading(walden, walden_se, BANDS["G6_walden"]),
        }
    return out


def old_box(p: dict) -> dict:
    """README §4, last reading: 25 °C against the older M1 box, within 2 SE or not."""
    tr = p["transport"]
    new = {
        "rho_g_cm3": p["rho_g_cm3"],
        "sigma_mS_cm": tr["sigma_mS_cm"],
        "sigma_NE_mS_cm": tr["sigma_NE_mS_cm"],
        "eta_mPa_s": {"mean": p["eta"]["eta_mPa_s"], "se": p["eta"]["eta_sd_mPa_s"]},
        "free_Li_fraction": p["ion_pairs"]["free_Li_fraction"],
        "t_plus_COM": tr["t_plus_COM"],
        "t_plus_SOL": tr["t_plus_SOL"],
        **{f"D_{s}_1e-10_m2_s": tr["D_1e-10_m2_s"][s] for s in ("Li", "PF6", "EC", "DMC", "EMC")},
    }
    out = {}
    for key, (value, se) in OLD_BOX_25.items():
        z = (new[key]["mean"] - value) / math.hypot(new[key]["se"], se)
        out[key] = {
            "new": [new[key]["mean"], new[key]["se"]],
            "old": [value, se],
            "difference_in_SE": z,
            "within_2_SE": abs(z) <= 2,
        }
    return out


def temperature_dependence(points: dict) -> dict:
    """α_P over the five temperatures (G2) and the activation energies over 10, 25, 45 °C (G5)."""
    temps = np.array([POINTS[t][0] for t in points])

    def line(rho: list[float]) -> float:
        return -float(np.polyfit(temps, np.log(rho), 1)[0])

    per = stat([line([p["rho_g_cm3"]["replicas"][r] for p in points.values()]) for r in range(len(REPLICAS))])
    exp = line([p["measured"]["rho_g_cm3"] for p in points.values()])
    chosen = [points[t] for t in ARRHENIUS]
    ea = activation([p["eta"]["eta_mPa_s"] for p in chosen], [p["eta"]["eta_sd_mPa_s"] for p in chosen])
    ea_exp = activation([p["measured"]["eta_mPa_s"] for p in chosen])[0]
    out = {
        "alpha_P_per_K": line([p["rho_g_cm3"]["mean"] for p in points.values()]),
        "alpha_P_se": per["se"],
        "alpha_P_measured": exp,
        "Ea_eta_kJ_mol": ea,
        "Ea_eta_measured": ea_exp,
        "bands_shown_only": {
            "G2_alpha_P": reading(per["mean"] / exp, per["se"] / exp, BANDS["G2_alpha_P"]),
            "G5_Ea_eta": reading(ea[0] / ea_exp, ea[1] / ea_exp, BANDS["G5_Ea_eta"]),
        },
    }
    if all(p["transport_reported"] for p in chosen):
        out["Ea_sigma_kJ_mol"] = activation(
            [p["transport"]["sigma_mS_cm"]["mean"] for p in chosen],
            [p["transport"]["sigma_mS_cm"]["se"] for p in chosen],
        )
    else:
        out["Ea_sigma_kJ_mol"] = None  # needs σ at 10 °C, which README §4 does not report
    return out


def git(folder: Path, *args: str) -> str:
    done = subprocess.run(["git", "-C", str(folder), *args], check=True, capture_output=True, text=True)
    return done.stdout.strip()


def committed(path: Path) -> bool:
    """The file is as in HEAD of this repository (git does not look through a linked study folder, so by content)."""
    try:
        return git(STUDIES, "rev-parse", f"HEAD:./{os.path.relpath(path, STUDIES)}") == git(
            STUDIES, "hash-object", str(path)
        )
    except subprocess.CalledProcessError:
        return False


def provenance(data: Path) -> dict:
    """Code and runs behind the numbers. No path of the machine."""
    import h5py

    package = Path(ucmd_analysis.__file__).parent
    runs = {stage: sorted(p.name for p in (data / "runs" / stage).iterdir()) for stage in ("npt", "nvt", "gk")}
    commits, engines = set(), set()
    for stage, names in runs.items():
        for name in names:
            folder = data / "runs" / stage / name
            commits |= set((folder / "engine_commits.txt").read_text().split())
            with h5py.File(folder / "out/trajectory.h5", "r") as fh:
                engines.add(str(fh["parameters/ucmd"].attrs["engine_version"]))
    jobs, code = data / "jobs.json", (HERE / "analyze.py", V1, POOL, STRUCTURE)
    return {
        "unitcellmd_commit": git(STUDIES, "rev-parse", "HEAD"),
        "uncommitted_changes": not all(committed(p) for p in (*code, LEDGER)),
        "ucmd_analysis_commit": git(package, "rev-parse", "HEAD"),
        "ucmd_analysis_uncommitted_changes": bool(git(package, "status", "--porcelain", "--", str(package))),
        "sha256": {p.relative_to(STUDIES).as_posix(): hashlib.sha256(p.read_bytes()).hexdigest() for p in code},
        "engine_checkout_commits": sorted(commits),
        "engine_versions_in_trajectories": sorted(engines),
        "runs": runs,
        "queue_jobs": json.loads(jobs.read_text()) if jobs.exists() else None,
        "windows": {
            "npt_ps": [NPT_SKIP_PS, 3000.0],
            "nvt_skip_ps": NVT_SKIP_PS,
            "nvt_blocks": BLOCKS,
            "fit_window_of_a_block": [WINDOW.start, WINDOW.stop],
            "gk_skip_ps": GK_SKIP_PS,
            "gk_segment_ps": {t: s for t, (_, s) in POINTS.items()},
            "structure_every_nth_frame": STRUCTURE_STRIDE,
        },
    }


def rounded(x, digits: int = 6):
    """Floats to `digits` significant digits, so that the file stays small and readable."""
    if isinstance(x, dict):
        return {k: rounded(v, digits) for k, v in x.items()}
    if isinstance(x, list | tuple):
        return [rounded(v, digits) for v in x]
    if isinstance(x, float | np.floating):
        return float(f"{x:.{digits}g}")
    return x


def cached(cache: Path, key: str, make) -> dict:
    path = cache / f"{key}.json"
    if not path.exists():
        part = path.with_suffix(".part")
        part.write_text(json.dumps(make()))
        part.rename(path)
        print(key, "done", flush=True)
    return json.loads(path.read_text())


def _task(args: tuple[str, str, Path, Path]) -> None:
    kind, name, data, cache = args
    if kind == "nvt":
        t = name.rsplit("_", 1)[0]
        cached(
            cache,
            f"nvt_{name}",
            lambda: nvt_run(
                data / f"runs/nvt/{name}/out/trajectory.h5", next(v[0] for k, v in POINTS.items() if tag(k) == t)
            ),
        )
    else:
        cached(cache, f"eta_{tag(name)}", lambda: viscosity(data, name))


def analyse(data: Path, cache: Path, jobs: int) -> dict:
    tasks = [("nvt", f"{tag(t)}_s{r}", data, cache) for t in POINTS for r in REPLICAS] + [
        ("eta", t, data, cache) for t in POINTS
    ]
    with ProcessPoolExecutor(jobs) as executor:
        list(executor.map(_task, tasks))
    points = {}
    for t in POINTS:
        runs = [json.loads((cache / f"nvt_{tag(t)}_s{r}.json").read_text()) for r in REPLICAS]
        failed = [f"{tag(t)}_s{r}" for r, x in zip(REPLICAS, runs, strict=True) if not x["T_com"]["ok"]]
        if failed:
            sys.exit(f"T_com fails in {failed}: README §4 does not allow this run; decide before averaging")
        points[t] = point(t, runs, density(data, t), json.loads((cache / f"eta_{tag(t)}.json").read_text()))
    return {
        "study": HERE.name,
        "provenance": provenance(data),
        "points": points,
        "temperature_dependence": temperature_dependence(points),
        "old_box_25C": old_box(points["25"]),
    }


def dump(doc: dict) -> str:
    """JSON with one line per innermost list or small dict."""
    text = json.dumps(rounded(doc), indent=1, ensure_ascii=False)
    return re.sub(r"[\[{][^\[\]{}]*[\]}]", lambda m: re.sub(r"\s*\n\s*", " ", m.group()), text) + "\n"


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--data", type=Path, default=HERE)
    ap.add_argument("--out", type=Path, default=HERE / "result" / "result.json")
    ap.add_argument("--cache", type=Path)
    ap.add_argument("--jobs", type=int, default=2)
    a = ap.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        cache = a.cache or Path(tmp)
        cache.mkdir(parents=True, exist_ok=True)
        doc = analyse(a.data.expanduser(), cache, a.jobs)
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(dump(doc))
    for t, p in doc["points"].items():
        s, e = p["transport"]["sigma_mS_cm"], p["eta"]
        bound, note = ">= " if e["lower_bound"] else "", "reported" if p["transport_reported"] else "not diffusive"
        print(
            f"{t:>4} C  rho {p['rho_g_cm3']['mean']:.4f}  eta {bound}{e['eta_mPa_s']:.2f} +- {e['eta_sd_mPa_s']:.2f}",
            end="",
        )
        print(f"  sigma {s['mean']:.2f} +- {s['se']:.2f} ({note})")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
