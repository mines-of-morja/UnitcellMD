"""Test 1 of verdicts.md again with the corrected viscosities of 2026-12-31_velcheck-transport (its README, section 4.4).

That study found that V-1's estimator, which gave the viscosities used in tests.py, reads 10 % (45 C) to 60 % (-20 C) too
low. Here: the temperature shift, the constant factor and the constant energy scale from its best values. The error in ln eta
is half of ln(high/low) of its range, read as one standard error; that is generous.

    ucmd-builder/.venv/bin/python studies/2026-12-31_velcheck-causes/corrected_eta.py      writes corrected_eta.json
"""

import json

import numpy as np
import tests as step3

BEST = {  # T in C: best, low, high in mPa s, and the certain factor against the measured value
    45: (4.9, 4.3, 5.6, 2.2),
    25: (8.8, 7.7, 9.6, 2.7),
    10: (17.0, 14.0, 19.0, 3.5),
    -5: (35.0, 30.0, 41.0, 4.8),
    -20: (125.0, 80.0, 190.0, 7.4),
}


def main():
    old = json.loads((step3.HERE / "tests.json").read_text())
    vft = old["measured_fits"]["eta_vft"]
    rows, col = {}, {"factor": [], "shift": [], "lambda": [], "sigma": []}
    for t, (best, low, high, _) in BEST.items():
        tk, err, was = t + 273.15, best * 0.5 * np.log(high / low), old["M1_per_T"][str(t)]
        s, ds = step3.shift_with_error(best, err, lambda x: step3.vft(x, *vft), tk)
        lam, dlam = tk / (tk + s), tk / (tk + s) ** 2 * ds
        measured = was["eta"] / was["ratio"]
        rows[str(t)] = {
            "eta_reported": was["eta"],
            "eta_corrected": best,
            "ratio": best / measured,
            "dT_eta_K": [s, ds],
            "dT_eta_K_before": was["dT_eta_K"],
            "dT_sigma_K": [was["dT_sigma_K"], was["dT_sigma_err"]],
            "sigma_minus_eta_in_SE": (was["dT_sigma_K"] - s) / np.hypot(ds, was["dT_sigma_err"]),
            "lambda_eta": [lam, dlam],
        }
        col["factor"].append((np.log(best / measured), err / best))
        col["shift"].append((s, ds))
        col["lambda"].append((lam, dlam))
        col["sigma"].append((was["dT_sigma_K"], was["dT_sigma_err"]))
    out = {"per_T": rows}
    for k, v in col.items():
        out[f"constant_{k}"] = step3.constant_fit([a for a, _ in v], [b for _, b in v])
    (step3.HERE / "corrected_eta.json").write_text(json.dumps(out, indent=1, default=float) + "\n")
    print(json.dumps(out, indent=1, default=float))


if __name__ == "__main__":
    main()
