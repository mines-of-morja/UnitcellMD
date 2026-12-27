"""SC-2 / A1.5 Q2: the HIP label check and the Green–Kubo table of the two velocity segments.

    ucmd-analysis/.venv/bin/python ../UnitcellMD-wtsc2/studies/2026-12-07_sc2-a15-gk-velocities/analyze.py OUT.json
    ... analyze.py --segment nvt-long OUT.json     # the C3 follow-up (README section 8): C2, C3 and C6 only
    ... analyze.py --diagnose nvt-long OUT.json    # README section 10: where the L++ gap of C2 comes from

Run from the workspace root (or anywhere: the segment folders are found next to this file, or in the folder that
`--runs` names) after both segments are done. The criteria are those of README section 4, fixed before the runs; this
script only applies them.

    ... analyze.py --diagnose nvt-long --runs ../UnitcellMD-wtsc2/studies/2026-12-07_sc2-a15-gk-velocities/runs OUT.json

`--diagnose` reads only the trajectory of section 9 (`result/sc2_a15_long.json`: package hash, engine, frames) and
refuses any other with exit 2; it applies the verdict rule of README section 10 E.

Memory: each segment is reduced to molecular centres of mass while it is read, one chunk of atoms at a time (since
2026-12-27, README section 10 H; before, every chunk was kept until the end). The Onsager functions of
ucmd-analysis see a trajectory with one pseudo-atom per molecule (its mass and summed charge). Centre-of-mass
positions and velocities are linear in the atoms', so the species currents and the barycentric displacements, and
with them every Onsager coefficient, are the same as from the full trajectory (test_analyze.py checks this).
"""

from __future__ import annotations

import argparse
import json
import math
import os
import subprocess
import sys
from pathlib import Path

os.environ.setdefault("HDF5_USE_FILE_LOCKING", "FALSE")  # as every analysis job of this study ran (README section 6)

import numpy as np
from ucmd_analysis import constants as c
from ucmd_analysis.fit import FitWindow
from ucmd_analysis.green_kubo import onsager_green_kubo, running_integral, species_current
from ucmd_analysis.io import Trajectory, read_h5md, system_from_json
from ucmd_analysis.molecules import barycentric
from ucmd_analysis.msd import cross_msd, msd_series
from ucmd_analysis.uncertainty import blocks, mean_sem

HERE = Path(__file__).resolve().parent
T_K = 293.15
SKIP_PS = 20.0  # README section 3: the first 20 ps of each segment are not analysed
PLATEAU_PS = (5.0, 10.0)  # README section 4, fixed before the runs
MAX_LAG_PS = 10.0
N_BLOCKS = 5
CATION, ANION = "Li", "PF6"
LABEL_RMS_MAX = 0.10  # C1: RMS of the relative residual per species
LABEL_STREAK_MAX = 10  # C1: longest streak of consecutive frames with a residual above one thermal speed
IMPL_SEM, IMPL_REL = 3.0, 0.02  # C2: |GK - Einstein, same window| <= 3 SEM + 2 %
NVE_SEM = 2.0  # C4: |NVT - NVE| <= 2 combined SEM
CHUNK = 2000
GAP_BLOCKS = (5, 20)  # README section 10: C2's five blocks, and twenty of 50 ps for a firmer SEM
GAP_TERMS = ("gk", "gk_kernel", "einstein_velocities", "einstein", "kernel", "edge", "consistency", "total")
# README section 10 E, the verdict on L++ (fixed 2026-12-24 and amended by the author on 2026-12-27, before the
# diagnosis runs); L in 1/(J m s)
GAP_CONSISTENCY_SMALL = 0.2e36  # (a): |consistency| <= 0.2 (5-block mean) ...
GAP_CONSISTENCY_SEM_20_MAX = 0.1e36  # ... its 20-block SEM <= 0.1 (amendment of 2026-12-27) ...
GAP_PATH_MAX_NM = 0.5  # ... and a Li+ path mismatch below 0.5 nm
GAP_CONSISTENCY_LARGE = 0.66e36  # (b): consistency >= 0.66, half the gap of section 9 (5-block mean) ...
GAP_SEM_20 = 3.0  # ... and its 20-block mean beyond 3 of its SEM; anything else is (c)
IDENTITY_KEYS = ("system_sha256", "engine_git_hash")  # with the frames and their times: the run of section 9


class Refused(Exception):
    """The input is not the one the criteria were fixed for: exit 2, nothing written."""


def com_doc(doc: dict) -> dict:
    """The system document with every molecule type reduced to one pseudo-atom (its mass and summed charge)."""
    types = {}
    for name, t in doc["molecule_types"].items():
        types[name] = {
            "atoms": [
                {
                    "mass_amu": float(sum(a["mass_amu"] for a in t["atoms"])),
                    "charge_e": float(sum(a.get("charge_e") or 0.0 for a in t["atoms"])),
                    "element": "X",
                }
            ],
            "bonds": [],
            "formal_charge_e": int(t.get("formal_charge_e", 0) or 0),
        }
    return {"components": doc["components"], "molecule_types": types}


def to_com(traj: Trajectory) -> tuple[np.ndarray, np.ndarray]:
    """Centre-of-mass positions and velocities, (frames, molecules, 3), molecules in canonical order."""
    xs, vs = [], []
    for mol in traj.system.species.values():  # dicts keep the manifest order: the canonical order
        w = mol.masses / mol.masses.sum()
        xs.append(np.einsum("fmad,a->fmd", traj.positions_nm[:, mol.atoms, :], w))
        vs.append(np.einsum("fmad,a->fmd", traj.velocities_nm_per_ps[:, mol.atoms, :], w))
    return np.concatenate(xs, axis=1), np.concatenate(vs, axis=1)


def com_trajectory(path: Path, start: int, stop: int | None = None, chunk: int = CHUNK) -> Trajectory:
    """Frames [start:stop] of an H5MD trajectory with velocities, as a trajectory of molecular centres of mass.

    Each chunk is reduced as soon as it is read, so one chunk of atoms is in memory at a time: for the 1 ns segment
    0.7 GB, and 2.9 GB of centres of mass, instead of 34 GB of atoms in float64. The numbers are the same, bit for
    bit, as from keeping every chunk (test_analyze.py)."""
    import h5py

    with h5py.File(path, "r") as fh:
        n = fh["particles/all/position/step"].shape[0]
    stop = n if stop is None else min(stop, n)
    doc, prov = None, None
    steps, times, boxes, xs, vs = [], [], [], [], []
    for a in range(start, stop, chunk):
        part = read_h5md(path, start=a, stop=min(a + chunk, stop), velocities=True)
        if doc is None:
            doc, prov = part.system.doc, part.provenance
        x, v = to_com(part)
        steps.append(part.steps)
        times.append(part.times_ps)
        boxes.append(part.boxes_nm)
        xs.append(x)
        vs.append(v)
        del part  # the atoms of this chunk
    return Trajectory(
        system_from_json(com_doc(doc)),
        np.concatenate(steps),
        np.concatenate(times),
        np.concatenate(xs),
        np.concatenate(boxes),
        prov,
        np.concatenate(vs),
    )


def thermal_speed(traj: Trajectory, temperature_K: float) -> np.ndarray:
    """sigma_v = sqrt(k_B T / M) per pseudo-atom (molecule), nm/ps: the spread of one velocity component."""
    return np.sqrt(c.BOLTZMANN_KJMOL_PER_K * temperature_K / traj.system.masses)


def label_check(traj: Trajectory, temperature_K: float) -> dict:
    """C1: stored centre-of-mass velocities against the central difference of the stored positions.

    r = |v_stored(t) - (x(t+h) - x(t-h)) / 2h| / (sqrt(3) sigma_v), per molecule and frame. A velocity written for
    the wrong molecule (labels permuted between positions and velocities) gives r of order one; the central
    difference of a correct trajectory gives r of order (omega h)^2 / 6 (README section 4)."""
    x, v = traj.positions_nm, traj.velocities_nm_per_ps
    dt = np.diff(traj.times_ps)
    if not np.allclose(dt, dt[0], rtol=1e-6):
        raise ValueError("frames are not equally spaced")
    h = float(dt[0])
    fd = (x[2:] - x[:-2]) / (2 * h)
    sigma = thermal_speed(traj, temperature_K)
    r = np.linalg.norm(v[1:-1] - fd, axis=2) / (math.sqrt(3) * sigma)  # (frames-2, molecules)
    streak = np.zeros(r.shape[1], dtype=int)
    longest = np.zeros(r.shape[1], dtype=int)
    for row in r > 1.0:
        streak = np.where(row, streak + 1, 0)
        longest = np.maximum(longest, streak)
    out = {}
    offset = 0
    for name, mol in traj.system.species.items():
        sel = slice(offset, offset + mol.count)
        offset += mol.count
        rs = r[:, sel]
        out[name] = {
            "rms": float(np.sqrt(np.mean(rs**2))),
            "max": float(rs.max()),
            "fraction_above_1": float(np.mean(rs > 1.0)),
            "longest_streak_above_1": int(longest[sel].max()),
            "tests": int(rs.size),
        }
    passed = all(
        s["rms"] <= LABEL_RMS_MAX and s["longest_streak_above_1"] <= LABEL_STREAK_MAX for s in out.values()
    )
    return {"species": out, "frame_interval_ps": h, "pass": passed}


def implementation_check(gk: dict) -> dict:
    """C2: Green–Kubo against the Einstein form over the same window, paired by block."""
    rows = {}
    for key in ("L_pp", "L_mm", "kappa_S_per_m", "t_plus_COM"):
        d, ref = gk["difference"][key], gk["einstein_same_window"][key]
        bound = IMPL_SEM * d["sem"] + IMPL_REL * abs(ref["mean"])
        rows[key] = {"difference": d, "bound": bound, "pass": bool(abs(d["mean"]) <= bound)}
    return {"rows": rows, "pass": all(r["pass"] for r in rows.values())}


def thermostat_check(nvt: dict, nve: dict) -> dict:
    """C4 (risk 4): the Green–Kubo self terms with and without the thermostat."""
    rows = {}
    for key in ("L_pp", "L_mm"):
        a, b = nvt["green_kubo"][key], nve["green_kubo"][key]
        bound = NVE_SEM * math.hypot(a["sem"], b["sem"])
        rows[key] = {"nvt": a, "nve": b, "bound": bound, "consistent": bool(abs(a["mean"] - b["mean"]) <= bound)}
    return {"rows": rows, "consistent": all(r["consistent"] for r in rows.values())}


def trajectory_path(name: str, runs: Path | None = None) -> Path:
    """The trajectory of segment `name` in `runs` (default: runs/ next to this file)."""
    path = (HERE / "runs" if runs is None else runs) / name / "out" / "trajectory.h5"
    if not path.is_file():
        raise Refused(f"no trajectory {path}: --runs names the folder that holds {name}/ (README section 10 E)")
    return path


def analysed_start(path: Path) -> tuple[int, np.ndarray]:
    """The first analysed frame (after the skipped 20 ps) and every frame time of the file."""
    import h5py

    with h5py.File(path, "r") as fh:
        times = np.asarray(fh["particles/all/position/time"][()], dtype=np.float64)
    return int(np.searchsorted(times, times[0] + SKIP_PS - 1e-9)), times


def trajectory_identity(path: Path) -> dict:
    """What identifies the analysed part of a segment, read without its frames: the package hash and the engine
    commit that the engine wrote into the file, the number of analysed frames and their first and last time."""
    start, times = analysed_start(path)
    prov = read_h5md(path, start=0, stop=1).provenance
    return {
        "provenance": {k: prov.get(k) for k in IDENTITY_KEYS},
        "frames": int(len(times) - start),
        "time_ps": [float(times[start]), float(times[-1])],
    }


def same_trajectory(identity: dict, reference: dict) -> list[str]:
    """The differences between a segment's identity and a result file's record of it (empty: the same run)."""
    diff = [
        f"{k}: {identity['provenance'].get(k)} against {reference['provenance'].get(k)}"
        for k in IDENTITY_KEYS
        if identity["provenance"].get(k) != reference["provenance"].get(k)
    ]
    if identity["frames"] != reference["frames"]:
        diff.append(f"frames: {identity['frames']} against {reference['frames']}")
    if not np.allclose(identity["time_ps"], reference["time_ps"], rtol=0, atol=1e-6):
        diff.append(f"time_ps: {identity['time_ps']} against {reference['time_ps']}")
    return diff


def git_state(path: Path) -> dict:
    """The commit of the repository that holds `path`, and whether tracked files below `path` differ from it."""

    def git(*args: str) -> str | None:
        r = subprocess.run(["git", "-C", str(path), *args], capture_output=True, text=True, check=False)
        return r.stdout.strip() if r.returncode == 0 else None

    status = git("status", "--porcelain", "--untracked-files=no", "--", ".")
    return {"commit": git("rev-parse", "HEAD"), "dirty": None if status is None else bool(status)}


def analysis_provenance() -> dict:
    """The analysis code of a result (invariant 9): this script's commit and ucmd-analysis's."""
    import ucmd_analysis

    return {
        "script": "studies/2026-12-07_sc2-a15-gk-velocities/analyze.py",
        "script_git": git_state(HERE),
        "ucmd_analysis_version": ucmd_analysis.__version__,
        "ucmd_analysis_git": git_state(Path(ucmd_analysis.__file__).resolve().parent),
        "numpy": np.__version__,
        "python": sys.version.split()[0],
    }


def segment(name: str, runs: Path | None = None) -> tuple[Trajectory, dict]:
    path = trajectory_path(name, runs)
    start, _ = analysed_start(path)
    traj = com_trajectory(path, start)
    gk = onsager_green_kubo(
        traj, T_K, CATION, ANION, plateau_ps=PLATEAU_PS, max_lag_ps=MAX_LAG_PS, n_blocks=N_BLOCKS,
        window=FitWindow(),
    )  # fmt: skip
    return traj, gk


def long_segment(name: str) -> dict:
    """README section 8: the longer NVT segment that C3 called for. Same window, lag and blocks as section 4.

    Frames are 10 fs apart, so C1 (its bound was derived for 5 fs) is not applied; it passed on both 5 fs segments.
    """
    traj, gk = segment(name)
    flat = {k: gk["plateau"][k]["flat"] for k in ("L_pp", "L_mm")}
    return {
        "criteria": "README section 8 (fixed before the run): section 4's C2, C3 and C6 on one longer NVT segment",
        "frames": len(traj),
        "time_ps": [float(traj.times_ps[0]), float(traj.times_ps[-1])],
        "C2_implementation": implementation_check(gk),
        "C3_plateau": gk["plateau"],
        "C3_verdict": "plateau resolved within 10 ps" if all(flat.values()) else "plateau not resolved within 10 ps",
        "C6_stride_study": gk["stride_study"],
        "onsager": {k: gk[k] for k in ("green_kubo", "einstein", "einstein_same_window", "difference")},
        "running": gk["running"],
        "provenance": traj.provenance,
    }


def lsq_weights(n: int) -> np.ndarray:
    """w_m, m = 0 … n−2, such that the least-squares slope of n equally spaced samples y_0 … y_{n−1} (spacing h)
    is Σ w_m (y_{m+1} − y_m) / h: the discrete parabola w_m = 6 (m+1)(n−1−m) / (n (n²−1)), which sums to one.

    So the Einstein value of a window, a least-squares slope of the MSD, is a parabola-weighted mean of the MSD's
    increments, and the Green–Kubo value of the same window an unweighted mean of the running integral."""
    if n < 2:
        raise ValueError("a slope needs two samples")
    m = np.arange(n - 1)
    return 6.0 * (m + 1) * (n - 1 - m) / (n * (n * n - 1.0))


def trapezoid_path(j: np.ndarray, dt_ps: float) -> np.ndarray:
    """∫₀ᵗ J dt' on the frames by the trapezoid rule, (frames, 3) in nm, zero at the first frame."""
    out = np.zeros_like(j)
    out[1:] = np.cumsum(0.5 * (j[1:] + j[:-1]), axis=0) * dt_ps
    return out


def gap_terms(traj: Trajectory, temperature_K: float, cation: str, anion: str, *, plateau_ps: tuple[float, float],
              max_lag_ps: float, n_blocks: int) -> dict:  # fmt: skip
    """README section 10: Green–Kubo against Einstein over one window, split per block into three terms.

    Per block and coefficient (L₊₊, L₋₋, L₊₋, in 1/(J m s)):
    - `gk`: the running integral averaged over the window, C2's Green–Kubo value.
    - `gk_kernel`: the same running integral weighted with the least-squares parabola (`lsq_weights`) of the
      Einstein fit.
    - `einstein_velocities`: the Einstein fit of the MSD of R̃(t) = ∫J dt, the species current integrated by the
      trapezoid rule on the frames: positions made from the velocities alone.
    - `einstein`: the Einstein fit of the MSD of the stored positions (barycentric species sums).
    - `kernel` = gk_kernel − gk: zero in expectation when the running integral is flat or linear in the window.
    - `edge` = einstein_velocities − gk_kernel: both from the velocities, and equal in expectation for any
      stationary current (the MSD increments of R̃ are the trapezoid running integral, exactly, on average); what is
      left are the edge terms of a finite block.
    - `consistency` = einstein − einstein_velocities: positions against the integral of the velocities. Minus the
      aliasing of the frame interval (≤ 0 for an autocorrelation) when the positions are the integral of the
      velocities; positive when the positions carry motion the velocities lack, or the velocities are too small.
    - `total` = einstein − gk = kernel + edge + consistency, exactly.
    The fits use exactly the window's lags (lo … hi inclusive). `path_mismatch_nm`: per block and ion species,
    max_t |R(t) − R(0) − R̃(t)|, which a jump of the stored positions (e.g. by a box vector) would show."""
    dt = np.diff(traj.times_ps)
    if not np.allclose(dt, dt[0], rtol=1e-6):
        raise ValueError("frames are not equally spaced")
    dt = float(dt[0])
    n_lag = round(max_lag_ps / dt) + 1
    lags = np.arange(n_lag) * dt
    lo, hi = plateau_ps
    inside = np.flatnonzero((lags >= lo - 1e-9) & (lags <= hi + 1e-9))
    first, last = int(inside[0]), int(inside[-1])
    if len(traj) // n_blocks < 4 * n_lag:
        raise ValueError(f"{n_blocks} blocks are too short for lags up to {max_lag_ps} ps")
    w = lsq_weights(last - first + 1)
    sp = traj.system.species
    ions = (cation, anion)
    j = {s: species_current(traj, sp[s]) for s in ions}
    r = {s: barycentric(traj, sp[s]).sum(axis=1) for s in ions}
    volumes = traj.volumes_nm3()
    pairs = {"L_pp": (cation, cation), "L_mm": (anion, anion), "L_pm": (cation, anion)}
    per: dict[str, dict[str, list[float]]] = {name: {t: [] for t in GAP_TERMS} for name in pairs}
    mismatch: dict[str, list[float]] = {s: [] for s in ions}

    def half_slope(a: np.ndarray, b: np.ndarray, same: bool) -> float:
        m = msd_series(a) if same else cross_msd(a, b)
        return 0.5 * float(np.polyfit(lags[first : last + 1], m[first : last + 1], 1)[0])

    for block in blocks(len(traj), n_blocks):
        v_m3 = float(volumes[block].mean()) * c.NM_IN_M**3
        pre = c.NM2_PER_PS_IN_M2_PER_S / (3 * c.BOLTZMANN_J_PER_K * temperature_K * v_m3)
        path = {s: trapezoid_path(j[s][block], dt) for s in ions}
        pos = {s: r[s][block] - r[s][block][0] for s in ions}
        for s in ions:
            mismatch[s].append(float(np.linalg.norm(pos[s] - path[s], axis=1).max()))
        for name, (a, b) in pairs.items():
            run = running_integral(j[a][block], j[b][block], dt, n_lag)
            v = {
                "gk": float(run[first : last + 1].mean()),
                "gk_kernel": float(w @ (0.5 * (run[first:last] + run[first + 1 : last + 1]))),
                "einstein_velocities": half_slope(path[a], path[b], a == b),
                "einstein": half_slope(pos[a], pos[b], a == b),
            }
            v = {k: pre * x for k, x in v.items()}
            v["kernel"] = v["gk_kernel"] - v["gk"]
            v["edge"] = v["einstein_velocities"] - v["gk_kernel"]
            v["consistency"] = v["einstein"] - v["einstein_velocities"]
            v["total"] = v["einstein"] - v["gk"]
            for k, x in v.items():
                per[name][k].append(x)

    def stat(values: list[float]) -> dict:
        mean, sem = mean_sem(values)
        return {"mean": mean, "sem": sem, "in_sem": mean / sem if sem > 0 else None, "blocks": values}

    return {
        "blocks": n_blocks,
        "window_lags_ps": [float(lags[first]), float(lags[last])],
        "terms": {name: {k: stat(x) for k, x in t.items()} for name, t in per.items()},
        "path_mismatch_nm": {s: {"max": max(x), "blocks": x} for s, x in mismatch.items()},
        "frame_interval_ps": dt,
    }


def verdict(gap: dict) -> dict:
    """README section 10 E, the verdict on L₊₊ as fixed on 2026-12-24 and amended by the author on 2026-12-27, both
    before the diagnosis ran.

    (a) statistics: |consistency| ≤ 0.2 (5-block mean), its 20-block SEM ≤ 0.1, and a Li⁺ path mismatch below
        0.5 nm;
    (b) positions and velocities disagree: consistency ≥ 0.66 (5-block mean) and its 20-block mean beyond 3 of
        its SEM (mean/SEM > 3);
    (c) anything else, reported as open with the numbers. Units of L: 10³⁶ (J m s)⁻¹."""
    c5 = gap["5"]["terms"]["L_pp"]["consistency"]
    c20 = gap["20"]["terms"]["L_pp"]["consistency"]
    path = gap["5"]["path_mismatch_nm"][CATION]["max"]
    z20 = c20["mean"] / c20["sem"] if c20["sem"] > 0 else math.copysign(math.inf, c20["mean"])
    if abs(c5["mean"]) <= GAP_CONSISTENCY_SMALL and c20["sem"] <= GAP_CONSISTENCY_SEM_20_MAX and path < GAP_PATH_MAX_NM:
        outcome, reading = "a", "statistics: positions and velocities agree; the gap is the kernel and edge terms"
    elif c5["mean"] >= GAP_CONSISTENCY_LARGE and z20 > GAP_SEM_20:
        outcome, reading = "b", "positions and velocities disagree: a question for the bridge's output"
    else:
        outcome, reading = "c", "anything else: reported as open, with the numbers"
    return {
        "rule": "README section 10 E (fixed 2026-12-24, amended by the author 2026-12-27, before any run)",
        "outcome": outcome,
        "reading": reading,
        "consistency_5_blocks": c5["mean"],
        "consistency_20_blocks": c20["mean"],
        "consistency_20_blocks_sem": c20["sem"],
        "consistency_20_blocks_in_sem": z20,
        "li_path_mismatch_nm": path,
    }


def diagnose(name: str, runs: Path | None = None, reference: Path | None = None) -> dict:
    """README section 10: the C2 values again, and the gap split into its terms with 5 and 20 blocks.

    Only the trajectory of section 9 is read: its identity must match `reference` (default
    result/sc2_a15_long.json), checked before the frames are read."""
    path = trajectory_path(name, runs)
    reference = HERE / "result" / "sc2_a15_long.json" if reference is None else reference
    identity = trajectory_identity(path)
    diff = same_trajectory(identity, json.loads(reference.read_text()))
    if diff:
        raise Refused(f"{path} is not the trajectory of {reference.name}: " + "; ".join(diff))
    traj, gk = segment(name, runs)
    gap = {
        str(nb): gap_terms(traj, T_K, CATION, ANION, plateau_ps=PLATEAU_PS, max_lag_ps=MAX_LAG_PS, n_blocks=nb)
        for nb in GAP_BLOCKS
    }
    return {
        "criteria": "README section 10 (fixed 2026-12-24, before this diagnosis was run)",
        "frames": len(traj),
        "time_ps": [float(traj.times_ps[0]), float(traj.times_ps[-1])],
        "same_trajectory_as": reference.name,
        "verdict": verdict(gap),
        "C2_reference": {k: gk[k] for k in ("green_kubo", "einstein_same_window", "difference")},
        "gap": gap,
        "label_check_10fs_info": label_check(traj, T_K),  # not a criterion: C1's bound was derived for 5 fs
        "provenance": traj.provenance,
        "analysis": analysis_provenance(),
    }


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("out", type=Path)
    ap.add_argument("--segment", choices=["nvt-long"], help="analyse only this follow-up segment (README section 8)")
    ap.add_argument("--diagnose", choices=["nvt-long"], help="split the C2 gap of this segment (README section 10)")
    ap.add_argument("--runs", type=Path, help="with --diagnose: the folder that holds the segment's folder "
                    "(default: runs/ next to this file)")  # fmt: skip
    args = ap.parse_args(argv)
    if args.runs is not None and not args.diagnose:
        ap.error("--runs goes with --diagnose")
    if args.diagnose:
        try:
            res = diagnose(args.diagnose, args.runs)
        except Refused as exc:
            print(f"refused: {exc}", file=sys.stderr)
            return 2
        args.out.parent.mkdir(parents=True, exist_ok=True)
        args.out.write_text(json.dumps(res, indent=1) + "\n")
        for nb in GAP_BLOCKS:  # what the verdict reads: both block counts and the Li+ path mismatch
            g = res["gap"][str(nb)]
            t = g["terms"]["L_pp"]
            terms = ", ".join(f"{k} {t[k]['mean']:.3e} ± {t[k]['sem']:.1e}" for k in GAP_TERMS[4:])
            print(f"L_pp, {nb} blocks: {terms}; Li+ path mismatch {g['path_mismatch_nm'][CATION]['max']:.3f} nm")
        v = res["verdict"]
        print(f"verdict (README section 10 E): ({v['outcome']}) {v['reading']}")
        return 0
    if args.segment:
        res = long_segment(args.segment)
        args.out.parent.mkdir(parents=True, exist_ok=True)
        args.out.write_text(json.dumps(res, indent=1) + "\n")
        print(f"C2: {'pass' if res['C2_implementation']['pass'] else 'FAIL'}; C3: {res['C3_verdict']}")
        return 0
    result: dict = {"criteria": "README section 4 (fixed before the runs)", "segments": {}}
    gks = {}
    for name in ("nvt", "nve"):
        traj, gk = segment(name)
        gks[name] = gk
        result["segments"][name] = {
            "frames": len(traj),
            "time_ps": [float(traj.times_ps[0]), float(traj.times_ps[-1])],
            "C1_label_check": label_check(traj, T_K),
            "C2_implementation": implementation_check(gk),
            "C3_plateau": gk["plateau"],
            "C6_stride_study": gk["stride_study"],
            "onsager": {k: gk[k] for k in ("green_kubo", "einstein", "einstein_same_window", "difference")},
            "running": gk["running"],
            "provenance": traj.provenance,
        }
        del traj
    result["C4_thermostat"] = thermostat_check(gks["nvt"], gks["nve"])
    result["C5_L_pm"] = {n: gks[n]["green_kubo"]["L_pm"] for n in gks}  # a consistency statement only (risk 3)
    segs = result["segments"].values()
    result["SC2_label_check_pass"] = all(s["C1_label_check"]["pass"] for s in segs)
    result["A15_implementation_pass"] = all(s["C2_implementation"]["pass"] for s in segs)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(result, indent=1) + "\n")
    print(
        f"C1 label check: {'pass' if result['SC2_label_check_pass'] else 'FAIL'}; "
        f"C2 GK = Einstein (same window): {'pass' if result['A15_implementation_pass'] else 'FAIL'}; "
        f"C4 NVT vs NVE: {'consistent' if result['C4_thermostat']['consistent'] else 'NOT consistent'}"
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
