"""D per species from the folded positions (centres.py), own mean squared displacement, against the numbers in A1's result.json.

    diffusion.py RESULT.json OUT.json CENTRES_DIR

Same choices as the project so that only the code differs: first 0.5 ns left out, five blocks, straight line over 0.1 to 0.5 of a block, slope/6.
Own: unwrapping, removal of the drift of the whole box (mass centre of all molecules), MSD by direct differences at every tenth lag of the
window. Then, with the viscosity of relaxation.py: D corrected for the box (Yeh–Hummer), and the radius R = k_B T/(6π η D).
"""

import json
import sys

import numpy as np

KB = 1.380649e-23
ETA = {"45": 4.9, "25": 8.8, "10": 17.0, "-5": 35.0, "-20": 125.0}  # mPa s, best estimates of README §4.4


def main() -> None:
    ref = json.load(open(sys.argv[1]))["points"]  # noqa: SIM115
    out = {}
    for t, eta in ETA.items():
        tag = "T" + t.replace("-", "m")
        T = ref[t]["T_K"]
        d, drift = {}, []
        for r in (1, 2, 3):
            z = np.load(f"{sys.argv[3]}/c_nvt_{tag}_s{r}.npz", allow_pickle=True)
            x, m, names = z["r"][z["t"] >= 500], z["mass"], z["names"]
            dt, L = float(z["t"][1] - z["t"][0]), float(z["box"][0])
            com = np.einsum("fia,i->fa", x, m) / m.sum()
            drift.append(float(np.abs(com - com[0]).max()))
            x = x - com[:, None]
            n = len(x) // 5
            lags = np.arange(int(0.1 * n), int(0.5 * n), 10)
            for s in dict.fromkeys(names.tolist()):
                y = x[:, names == s]
                sl = []
                for b in range(5):
                    w = y[b * n : (b + 1) * n]
                    msd = [((w[k:] - w[:-k]) ** 2).sum(-1).mean() for k in lags]
                    sl.append(np.polyfit(lags * dt, msd, 1)[0] / 6 * 1e4)  # nm²/ps = 1e-6 m²/s -> 1e-10 m²/s
                d.setdefault(s, []).append(float(np.mean(sl)))
        yh = 2.837297 * KB * T / (6 * np.pi * eta * 1e-3 * L * 1e-9) * 1e10
        row = {"drift_of_the_box_nm": max(drift), "yeh_hummer_1e-10": round(yh, 4), "species": {}}
        for s, v in d.items():
            p = ref[t]["transport"]["D_1e-10_m2_s"][s]["mean"]
            D = float(np.mean(v))
            row["species"][s] = {"own": round(D, 4), "se": round(float(np.std(v, ddof=1) / 3**0.5), 4), "project": round(p, 4), "ratio": round(D / p, 4),
                                 "corrected": round(D + yh, 4), "R_nm": round(KB * T / (6 * np.pi * eta * 1e-3 * (D + yh) * 1e-10) * 1e9, 3)}  # fmt: skip
        out[t] = row
        print(t, "drift", f"{max(drift):.1e}", "YH", round(yh, 3), {s: (v["own"], v["ratio"], v["R_nm"]) for s, v in row["species"].items()}, flush=True)
    json.dump(out, open(sys.argv[2], "w"), indent=1)  # noqa: SIM115


if __name__ == "__main__":
    main()
