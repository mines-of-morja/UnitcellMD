"""What another charge set does to the cohesion of EMC, DMC and EC at unchanged structure and unchanged LJ terms.

Charges: LigParGen's 1.14*CM1A of the package, and the RESP charges of Wang & Wu 2026 (SI Table 7) as R0's packages
carry them (atom plus Drude charge). Both on the stored frames of the CM1A liquid. With diffusion of the same pairs of
models from their SI Table 13 this says whether cohesion and speed change together.

    ucmd-engine/bridge/.venv/bin/python studies/2026-12-31_velcheck-causes/charge_swap.py UCMD_ROOT RUNS   (RUNS: ~/ucmd-runs)
Writes charge_swap.json. CPU, 2 threads, about a minute.
"""

import json
import sys
from pathlib import Path

import dmc_models as base
import h5py
import numpy as np

HERE = Path(__file__).resolve().parent
R0 = "2026-12-12_pol-c0-neat-r0/packages/{}_200.ucsys"
CASES = {  # package of the CM1A model, its trajectory, times in ps
    "EMC": ("2026-12-31_cohesion-step2/packages/emc_b1.ucsys",
            "2026-11-28_v1-viscosity-gk/runs/emc_s1a/out/trajectory.h5", np.arange(100, 601, 50)),
    "DMC": ("2026-12-31_cohesion-step2/packages/dmc_m1.ucsys",
            "2026-11-17_solvent-densities-tail-on/runs/dmc_pure/T25C/out/trajectory.h5", np.arange(250, 501, 25)),
    "EC": ("2026-12-31_cohesion-step2-ec/packages/ec_m0.ucsys",
           "2026-11-20_ec-opls-test/runs/ec_ligpargen_1000/T39C/out/trajectory.h5", np.arange(500, 2001, 150)),
}  # fmt: skip
WANG_D = {  # 1e-9 m2/s, SI Table 13: 1.14CM1A, RESP
    "EMC": (0.4137, 0.5460),
    "DMC": (0.6016, 1.0320),
    "EC": (0.4375, 0.0604),
}


def only_molecule(path):
    doc = json.loads((path / "system.json").read_text())
    (mol,) = doc["molecule_types"].values()
    return mol


def frames(path, times, n_atoms):
    with h5py.File(path, "r") as fh:
        g = fh["particles/all/position"]
        t = g["time"][()]
        pick = sorted({int(np.argmin(abs(t - p))) for p in times})
        x = np.array([g["value"][i] for i in pick], dtype=float)
        box = fh["particles/all/box/edges"]
        b = (
            np.array([box["value"][i] for i in pick], dtype=float)
            if isinstance(box, h5py.Group)
            else np.array([box[()]] * len(pick), dtype=float)
        )
    if b.ndim == 3:
        b = np.array([np.diag(m) for m in b])
    x = x.reshape(len(x), -1, n_atoms, 3)
    return x - b[:, None, None] * np.round((x - x[:, :, :1]) / b[:, None, None]), b


def main():
    root, runs = Path(sys.argv[1]), Path(sys.argv[2])
    out = {}
    for name, (package, traj, times) in CASES.items():
        cm1a, resp = only_molecule(runs / package), only_molecule(runs / R0.format(name.lower()))
        el = [a["element"] for a in cm1a["atoms"]]
        assert el == [a["element"] for a in resp["atoms"]]
        assert [b["atoms"] for b in cm1a["bonds"]] == [b["atoms"] for b in resp["bonds"]]
        q1 = np.array([a["charge_e"] for a in cm1a["atoms"]])
        if name == "EMC":
            q1 = q1 * 1.14  # the B1 package is M1 / 1.14
        q2 = np.array([a["charge_e"] for a in resp["atoms"]])
        path = root / "studies" / traj
        x, box = frames(path if path.exists() else runs / traj, times, len(el))
        row = {
            "frames": len(x),
            "D_1e-9_m2_s": dict(zip(("CM1A", "RESP"), WANG_D[name], strict=True)),
        }
        for label, q in (("CM1A", q1), ("RESP", q2)):
            assert abs(q.sum()) < 2e-3
            dip = np.linalg.norm(np.einsum("a,fmax->fmx", q, x), axis=-1) * 48.0320471
            ctx = base.context(
                np.ones(len(q)), np.ones(len(q)), q, "geometric", x.shape[1], box[0], True
            )
            u = [
                base.energy(ctx, f.reshape(-1, 3), b) / x.shape[1]
                for f, b in zip(x, box, strict=True)
            ]
            h = [i for i, e in enumerate(el) if e == "H"]
            row[label] = {
                "u_coulomb_kJ_mol": float(np.mean(u)),
                "dipole_D_rms": float(np.sqrt((dip**2).mean())),
                "mean_H_charge": float(q[h].mean()),
            }
        out[name] = row
    (HERE / "charge_swap.json").write_text(json.dumps(out, indent=1) + "\n")
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
