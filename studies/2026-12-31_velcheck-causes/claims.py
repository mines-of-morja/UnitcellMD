"""Second look at two claims of verdicts.md: the reversed order EC/DMC (test 4) and the cohesion slope (test 5).

(b) Two-state estimate: D_i = (1 - a_i) D_free,i + a_i D_Li, a_i = share of solvent i bound to Li+. A crude picture (bound
    molecules move with Li+), checked on the measured liquid, where the salt-free ratio is known.
(c) Slope of ln(eta/eta_exp) against excess heat of vaporization over four DMC models, each model left out once.

    ucmd-builder/.venv/bin/python studies/2026-12-31_velcheck-causes/claims.py      -> claims.json
"""

import json
from pathlib import Path

import numpy as np
import tests as step3

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]


def free(d, share, d_li):
    """Diffusion of the unbound molecules in the two-state picture."""
    return (d - share * d_li) / (1 - share)


def slope(names):
    ms = [step3.DMC_MODELS[n] for n in names]
    x = np.array([m["dHvap"] - step3.DMC_EXP["dHvap"] for m in ms])
    y = np.array([np.log(m["eta"] / step3.DMC_EXP["eta"]) for m in ms])
    e = np.array([m["eta_err"] / m["eta"] for m in ms])
    s = float(np.sum(x * y / e**2) / np.sum(x**2 / e**2))
    return {
        "slope": s,
        "err": float(np.sum(x**2 / e**2) ** -0.5),
        "per_model": dict(zip(names, (y / x).round(3).tolist(), strict=True)),
    }


def main():
    led = json.loads((ROOT / "docs/research/summary/literature.json").read_text())["entries"]
    shell = json.loads((HERE / "li_shell.json").read_text())
    m1 = json.loads(
        (ROOT / "studies/2026-12-21_gruber-m1-control-A1/result/result.json").read_text()
    )
    out = {}

    d = {s: v["mean"] for s, v in m1["points"]["25"]["transport"]["D_1e-10_m2_s"].items()}
    a = {s: v[0] for s, v in shell["bound_share"].items()}
    f = {s: free(d[s], a[s], d["Li"]) for s in ("EC", "DMC", "EMC")}
    count = shell["replicas"][0]["count"]
    solvent = sum(count[s] for s in ("EC", "DMC", "EMC", "VC"))
    out["M1_25C"] = {
        "x_EC": count["EC"] / solvent,
        "solvent_per_Li": solvent / count["Li"],
        "bound_share": a,
        "D_EC_over_D_DMC": d["EC"] / d["DMC"],
        "free_molecules_only": f["EC"] / f["DMC"],
    }

    dif, ram = (
        led["nmr_uchida2021_diffusion_ec_dmc"]["value"],
        led["raman_uchida2021_ec_dmc"]["value"],
    )
    rows = []
    for i, x in enumerate(ram["x_EC"]):
        if x == 0:
            continue
        n = ram["solvent_per_Li"]
        a_ec = ram["n_EC"][i] / (n * x)
        a_dmc = (ram["n_DMC_ct"][i] + ram["n_DMC_cc"][i]) / (n * (1 - x))
        s = dif["LiPF6"]
        assert s["x_EC"][i] == x
        fe, fd = free(s["D_EC"][i], a_ec, s["D_Li"][i]), free(s["D_DMC"][i], a_dmc, s["D_Li"][i])
        rows.append(
            {
                "x_EC": x,
                "bound_share_EC": a_ec,
                "bound_share_DMC": a_dmc,
                "D_EC_over_D_DMC": s["D_EC"][i] / s["D_DMC"][i],
                "free_molecules_only": fe / fd,
                "salt_free_measured": dif["solvent"]["D_EC"][i] / dif["solvent"]["D_DMC"][i],
            }
        )
    out["measured_EC_DMC_1_mol_per_kg"] = rows

    # M1's free molecules with the bound shares of the measured liquid at the nearest x_EC (0.355)
    ref = next(r for r in rows if r["x_EC"] == 0.355)
    swap = {
        s: (1 - b) * f[s] + b * d["Li"]
        for s, b in (("EC", ref["bound_share_EC"]), ("DMC", ref["bound_share_DMC"]))
    }
    total = np.log(out["M1_25C"]["D_EC_over_D_DMC"] / ref["D_EC_over_D_DMC"])
    out["share_of_the_reversal"] = {
        "M1_with_measured_bound_shares": swap["EC"] / swap["DMC"],
        "log_share_from_the_Li_shell": float(
            np.log(out["M1_25C"]["D_EC_over_D_DMC"] / (swap["EC"] / swap["DMC"])) / total
        ),
        "log_share_from_the_free_molecules": float(
            np.log(out["M1_25C"]["free_molecules_only"] / ref["free_molecules_only"]) / total
        ),
    }

    s = led["nmr_uchida2021_diffusion_ec_dmc"]["value"]["LiPF6"]
    j = s["x_EC"].index(0.355)
    yh = m1["points"]["25"]["transport"]["yeh_hummer_dD_1e-10_m2_s"]
    out["measured_over_M1_with_Yeh_Hummer"] = {
        k: s[f"D_{k}"][j] / (d[k] + yh) for k in ("EC", "DMC", "Li", "PF6")
    }

    names = list(step3.DMC_MODELS)
    out["cohesion_slope"] = {"all": slope(names)}
    for n in names:
        out["cohesion_slope"][f"without {n}"] = slope([k for k in names if k != n])
    (HERE / "claims.json").write_text(json.dumps(out, indent=1) + "\n")
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
