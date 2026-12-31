"""E3, direct: integrate two velocity Verlet steps from a stored frame and compare with the next stored frame.

    replay.py REPO PACKAGE.ucsys pairs.npz OUT.json          (tools/oracle/.venv; about 10 s per pair)

Forces: OpenMM CPU platform, System built by tools/oracle from the package (cutoff 1.4 nm, PME). The thermostat (Nose-Hoover, tau 1 ps)
is not replayed; its friction enters the fit as a term proportional to v.
  dx_obs = lam_x dx_replay                       lam_x = f     if the time label were wrong by the factor f
  dv_obs = lam_v dv_replay + kappa v             lam_v = f too (dv = F/m dt), and per element it tests the mass used in the run
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import openmm as mm

ELEMENTS = {1.008: "H", 6.941: "Li", 12.011: "C", 15.999: "O", 15.9994: "O", 18.998: "F", 30.974: "P"}


def fit(m, y, *cols):
    """Mass-weighted least squares y = sum_k c_k cols_k; coefficients and standard errors."""
    w = np.sqrt(np.repeat(m, 3))
    a = np.stack([c.ravel() * w for c in cols], 1)
    b = y.ravel() * w
    c, *_ = np.linalg.lstsq(a, b, rcond=None)
    r = b - a @ c
    cov = np.linalg.inv(a.T @ a) * (r @ r) / (len(b) - a.shape[1])
    return c, np.sqrt(np.diag(cov)), float(np.sqrt((r @ r) / (b @ b)))


def main() -> int:
    repo, pkg, npz, out = map(Path, sys.argv[1:5])
    sys.path.insert(0, str(repo / "tools/oracle"))
    import oracle

    d = np.load(npz)
    top = oracle.load_topology(pkg)
    m = top.masses_amu
    assert np.abs(m - d["m"]).max() < 1e-9, "the masses of the run differ from the package"
    ctx = mm.Context(oracle.molecular_system(top, cutoff_nm=1.4, ewald_tolerance=1e-5), mm.VerletIntegrator(0.001),
                     mm.Platform.getPlatformByName("CPU"), {"Threads": "2"})  # fmt: skip

    def acc(x, box):
        ctx.setPeriodicBoxVectors(*(mm.Vec3(*map(float, r)) for r in box))
        ctx.setPositions(x)
        return np.asarray(ctx.getState(getForces=True).getForces(asNumpy=True)._value) / m[:, None]

    el = np.array([ELEMENTS[q] for q in m])
    rows = []
    for k in range(0, len(d["t"]), 2):
        x0, v0, x1, v1 = (d[q][k + s].astype(float) for s in (0, 1) for q in ("x", "v"))
        label = d["t"][k + 1] - d["t"][k]
        dt, box = 0.001, d["box"][k]
        x, v, a = x0, v0, acc(x0, box)
        for _ in range(2):
            v = v + 0.5 * dt * a
            x = x + dt * v
            a = acc(x, box)
            v = v + 0.5 * dt * a
        (lx,), (ex,), rx = fit(m, x1 - x0, x - x0)
        (lv, kap), (ev, ek), rv = fit(m, v1 - v0, v - v0, v0)
        row = {"t_ps": float(d["t"][k]), "label_ps": float(label), "lam_x": lx, "se_x": ex, "res_x": rx, "lam_v": lv, "se_v": ev, "res_v": rv,
               "kappa": kap, "se_kappa": ek, "lam_v_element": {}}  # fmt: skip
        for e in np.unique(el):
            s = el == e
            (c, _), (se, _), _ = fit(m[s], (v1 - v0)[s], (v - v0)[s], v0[s])
            row["lam_v_element"][e] = [c, se]
        rows.append(row)
        print(
            f"t {row['t_ps']:.3f} label {label:.6f} ps: lam_x {lx:.7f} +- {ex:.1e} (res {rx:.1e})  lam_v {lv:.7f} +- {ev:.1e} (res {rv:.1e})"
            f"  kappa {kap:+.1e}\n   ",
            "  ".join(f"{e} {c:.6f}({se:.0e})" for e, (c, se) in row["lam_v_element"].items()),
            flush=True,
        )
    out.write_text(json.dumps(rows, indent=1))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
