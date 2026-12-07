"""ADR 0020 transport check: temperature of the molecule centres from stored velocities.

    HDF5_USE_FILE_LOCKING=FALSE ucmd-analysis/.venv/bin/python tcom_check.py TRAJ.h5 SKIP_PS > json

T_com = 2 KE_com / ((3 N_mol - 3) k_B), KE_com from the centre-of-mass velocities of the molecules (molecule_index),
frames after SKIP_PS, 10 blocks for the standard error. T_on is the all-atom on-step temperature (3N - 3 dof).
"""

import json
import sys

import h5py
import numpy as np

K_B = 1.380649e-23 * 6.02214076e23 / 1000.0  # kJ mol-1 K-1, CODATA 2018


def main() -> None:
    path, skip = sys.argv[1], float(sys.argv[2])
    with h5py.File(path, "r") as f:
        g = f["particles/all"]
        m = g["mass"][:]
        mi = g["molecule_index"][:]
        n_mol = int(mi.max()) + 1
        mol_mass = np.bincount(mi, weights=m)
        t = g["velocity/time"][:]
        tcom, ton = [], []
        for i in np.flatnonzero(t >= skip):
            v = g["velocity/value"][i].astype(np.float64)
            p = np.stack([np.bincount(mi, weights=m * v[:, d]) for d in range(3)], axis=1)
            vcm = p / mol_mass[:, None]
            tcom.append(float(np.sum(mol_mass[:, None] * vcm**2) / ((3 * n_mol - 3) * K_B)))
            ton.append(float(np.sum(m[:, None] * v**2) / ((3 * len(m) - 3) * K_B)))
    tcom, ton = np.array(tcom), np.array(ton)
    blocks = np.array_split(tcom, 10)
    se = float(np.std([b.mean() for b in blocks], ddof=1) / np.sqrt(len(blocks)))
    print(json.dumps({"frames": len(tcom), "T_com_K": float(tcom.mean()), "T_com_stderr_K": se,
                      "T_onstep_K": float(ton.mean())}, indent=1))


if __name__ == "__main__":
    main()
