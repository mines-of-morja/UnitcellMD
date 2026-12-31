"""σ from the collective charge displacement, own code, against A1's result.json. Usage: conductivity.py RESULT.json CENTRES_DIR

σ = e²/(6 V k_B T) d/dt ⟨|Σ z_i Δr_i|²⟩, formal charges ±1, box centre removed, 0.5 ns left out, five blocks, line over 0.1 to 0.5 of a block (every lag).
"""

import json
import sys

import numpy as np

from relaxation import msd_all

E, KB = 1.602176634e-19, 1.380649e-23
ref = json.load(open(sys.argv[1]))["points"]  # noqa: SIM115
for t in ("45", "25", "10", "-5", "-20"):
    T, s = ref[t]["T_K"], []
    for r in (1, 2, 3):
        z = np.load(f"{sys.argv[2]}/c_nvt_T{t.replace('-', 'm')}_s{r}.npz", allow_pickle=True)
        q = np.where(z["names"] == "Li", 1.0, np.where(z["names"] == "PF6", -1.0, 0.0))
        x = np.einsum("fia,i->fa", z["r"][z["t"] >= 500], q)  # neutral in total: the drift of the box drops out
        dt, V, n = float(z["t"][1] - z["t"][0]), float(z["box"].prod()), len(x) // 5
        lags = np.arange(int(0.1 * n), int(0.5 * n))
        sl = [np.polyfit(lags * dt, msd_all(x[b * n : (b + 1) * n].T, int(0.5 * n)).sum(0)[lags], 1)[0] for b in range(5)]
        s.append(np.mean(sl) * 1e-18 / 1e-12 * E**2 / (6 * V * 1e-27 * KB * T) * 10)  # S/m -> mS/cm
    p = ref[t]["transport"]["sigma_mS_cm"]
    print(t, "own", np.round(s, 3), "project", np.round(p["replicas"], 3), "ratio of means", round(np.mean(s) / p["mean"], 4), flush=True)
