"""SC-2 / A1.5 Q2: the HIP label check and the Green–Kubo table of the two velocity segments.

    ucmd-analysis/.venv/bin/python ../UnitcellMD-wtsc2/studies/2026-12-07_sc2-a15-gk-velocities/analyze.py OUT.json
    ... analyze.py --segment nvt-long OUT.json     # the C3 follow-up (README section 8): C2, C3 and C6 only

Run from the workspace root (or anywhere: the segment folders are found next to this file) after both segments are
done. The criteria are those of README section 4, fixed before the runs; this script only applies them.

Memory: each segment is reduced to molecular centres of mass while it is read, in chunks. The Onsager functions of
ucmd-analysis see a trajectory with one pseudo-atom per molecule (its mass and summed charge). Centre-of-mass
positions and velocities are linear in the atoms', so the species currents and the barycentric displacements, and
with them every Onsager coefficient, are the same as from the full trajectory (test_analyze.py checks this).
"""

from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path

import numpy as np
from ucmd_analysis import constants as c
from ucmd_analysis.fit import FitWindow
from ucmd_analysis.green_kubo import onsager_green_kubo
from ucmd_analysis.io import Trajectory, read_h5md, system_from_json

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
    """Frames [start:stop] of an H5MD trajectory with velocities, as a trajectory of molecular centres of mass."""
    import h5py

    with h5py.File(path, "r") as fh:
        n = fh["particles/all/position/step"].shape[0]
    stop = n if stop is None else min(stop, n)
    parts = []
    for a in range(start, stop, chunk):
        parts.append(read_h5md(path, start=a, stop=min(a + chunk, stop), velocities=True))
    first = parts[0]
    xv = [to_com(p) for p in parts]
    return Trajectory(
        system_from_json(com_doc(first.system.doc)),
        np.concatenate([p.steps for p in parts]),
        np.concatenate([p.times_ps for p in parts]),
        np.concatenate([x for x, _ in xv]),
        np.concatenate([p.boxes_nm for p in parts]),
        first.provenance,
        np.concatenate([v for _, v in xv]),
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


def segment(name: str) -> tuple[Trajectory, dict]:
    path = HERE / "runs" / name / "out" / "trajectory.h5"
    import h5py

    with h5py.File(path, "r") as fh:
        times = np.asarray(fh["particles/all/position/time"][()])
    start = int(np.searchsorted(times, times[0] + SKIP_PS - 1e-9))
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


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("out", type=Path)
    ap.add_argument("--segment", choices=["nvt-long"], help="analyse only this follow-up segment (README section 8)")
    args = ap.parse_args(argv)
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
