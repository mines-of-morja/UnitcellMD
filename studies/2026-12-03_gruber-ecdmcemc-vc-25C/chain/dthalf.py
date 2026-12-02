"""dT_half (ADR 0020): the half-step minus on-step kinetic temperature, from stored forces.

    HDF5_USE_FILE_LOCKING=FALSE ucmd-analysis/.venv/bin/python dthalf.py DT_FS SKIP_PS TRAJ.h5... > json

dT_half = dt^2 <sum_i F_i^2 / (4 m_i)> / (N_dof k_B), N_dof = 3N - 3 (no constraints), units nm, ps, amu, kJ/mol.
Frames are pooled over the files; the error is the standard error over files (blocks).
"""

from __future__ import annotations

import json
import sys

import h5py
import numpy as np

K_B = 1.380649e-23 * 6.02214076e23 / 1000.0  # kJ mol-1 K-1, CODATA 2018


def dthalf(path: str, dt_fs: float, skip_ps: float) -> tuple[float, int]:
    with h5py.File(path, "r") as h:
        g = h["particles/all"]
        mass = g["mass"][:]
        t = g["force/time"][:]
        keep = np.flatnonzero(t >= skip_ps)
        f = g["force/value"]
        vals = [float(np.sum(f[i].astype(np.float64) ** 2 / (4.0 * mass[:, None]))) for i in keep]
    n_dof = 3 * len(mass) - 3
    dt = dt_fs * 1e-3
    return dt * dt * float(np.mean(vals)) / (n_dof * K_B), len(vals)


def main() -> None:
    dt_fs, skip = float(sys.argv[1]), float(sys.argv[2])
    per = [dthalf(p, dt_fs, skip) for p in sys.argv[3:]]
    v = np.array([x for x, _ in per])
    out = {
        "dt_fs": dt_fs,
        "dT_half_K": float(np.mean(v)),
        "dT_half_per_file_K": v.tolist(),
        "frames_per_file": [n for _, n in per],
        "stderr_K": float(np.std(v, ddof=1) / np.sqrt(len(v))) if len(v) > 1 else None,
    }
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
