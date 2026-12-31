"""What do fixed-charge models that get neat DMC right do differently? M1's DMC beside TraPPE-UA and GAFF2.

(1) Numbers per molecule: sums of C6 and C12 over all atom pairs of two molecules, dipole of the liquid geometry.
(2) Fixed structure: the intermolecular Coulomb and LJ energy per molecule of each model on the same stored frames of
    M1's neat DMC (the frames of cohesion step 0). TraPPE's sites sit on M1's heavy atoms. M1 must reproduce step 0.
Fixed structure means: no model gets the liquid it would make itself. Differences below 2 kJ/mol are not read.

    TRAJ=.../2026-11-17_solvent-densities-tail-on/runs/dmc_pure/T25C/out/trajectory.h5 \\
        ucmd-engine/bridge/.venv/bin/python studies/2026-12-31_velcheck-causes/dmc_models.py PACKAGE.ucsys
Writes dmc_models.json. PACKAGE: any M1 package of neat DMC (atoms, charges, LJ types). CPU, 2 threads, about a minute.
"""

import json
import os
import sys
from pathlib import Path

import h5py
import numpy as np
import openmm as mm
from openmm import unit

HERE = Path(__file__).resolve().parent
KCAL = 4.184
RMIN = 2 ** (1 / 6)
RT = 8.31446261815324e-3 * 298.15
CUT_NM = 1.4
TIMES_PS = np.arange(250.0, 501.0, 25.0)

# TraPPE-UA with new charges, Luo et al. 2023 (10.1021/acs.jpcb.2c06993), Table 1: sigma nm, epsilon kJ/mol, q.
# Hydrogens have no site. Lorentz-Berthelot rule. O1 is the carbonyl O.
TRAPPE = {
    "C": (0.382, 0.3326, 0.932),
    "Oc": (0.305, 0.6568, -0.614),
    "Oe": (0.280, 0.4573, -0.448),
    "Me": (0.375, 0.8148, 0.289),
    "H": (0.1, 0.0, 0.0),
}
# RESP charges on the same OPLS-AA LJ terms as M1: Wang & Wu 2026, SI Table 7 (C52, O52, O51, C51, H51). Their LJ
# types (SI Fig. 2) equal M1's for DMC. With these charges they find D 1.03 instead of 0.60e-9 m2/s.
RESP_Q = {"C": 1.0706, "Oc": -0.6592, "Oe": -0.4672, "Me": 0.0635, "H": 0.0660}
# GAFF2, LJ only: gaff-2.11.dat of openmmforcefields, types c, o, os, c3, h1: Rmin/2 in angstrom, kcal/mol.
# The charges that Wei et al. 2026 used with it are not in their main text, so no Coulomb energy is given.
GAFF2 = {
    k: (2 * r / 10 / RMIN, e * KCAL, 0.0)
    for k, (r, e) in {
        "C": (1.8606, 0.0988),
        "Oc": (1.7107, 0.1463),
        "Oe": (1.7713, 0.0726),
        "Me": (1.9069, 0.1078),
        "H": (1.3593, 0.0208),
    }.items()
}


def roles(mol):
    """Role of each atom of the molecule: C (carbonyl), Oc, Oe, Me, H."""
    el = [a["element"] for a in mol["atoms"]]
    near = {i: set() for i in range(len(el))}
    for b in mol["bonds"]:
        i, j = b["atoms"] if isinstance(b, dict) else b[:2]
        near[i].add(j)
        near[j].add(i)
    out = []
    for i, e in enumerate(el):
        if e == "H":
            out.append("H")
        elif e == "O":
            out.append("Oc" if len(near[i]) == 1 else "Oe")
        else:
            out.append("Me" if any(el[j] == "H" for j in near[i]) else "C")
    assert sorted(out) == ["C"] + ["H"] * 6 + ["Me"] * 2 + ["Oc"] + ["Oe"] * 2
    return out


def pair_table(sig, eps, rule):
    s = (
        np.sqrt(sig[:, None] * sig[None])
        if rule == "geometric"
        else 0.5 * (sig[:, None] + sig[None])
    )
    return s, np.sqrt(eps[:, None] * eps[None])


def sums(sig, eps, rule):
    """Sum over all atom pairs of two molecules: C6 in kJ/mol nm6, C12 in kJ/mol nm12."""
    s, e = pair_table(sig, eps, rule)
    return float((4 * e * s**6).sum()), float((4 * e * s**12).sum())


def context(sig, eps, q, rule, n_mol, box, coulomb):
    """OpenMM energy of the intermolecular part only: every pair inside a molecule is excluded."""
    n = len(sig)
    system = mm.System()
    system.setDefaultPeriodicBoxVectors(*np.diag(box))
    for _ in range(n * n_mol):
        system.addParticle(1.0)
    if coulomb:
        f = mm.NonbondedForce()
        f.setNonbondedMethod(mm.NonbondedForce.PME)
        f.setEwaldErrorTolerance(1e-5)
        for _ in range(n_mol):
            for a in range(n):
                f.addParticle(q[a], 0.1, 0.0)
        for m in range(n_mol):
            for a in range(n):
                for b in range(a):
                    f.addException(m * n + a, m * n + b, 0.0, 0.1, 0.0)
        f.setUseDispersionCorrection(False)
    else:
        mix = "sqrt(s1*s2)" if rule == "geometric" else "0.5*(s1+s2)"
        f = mm.CustomNonbondedForce(f"4*sqrt(e1*e2)*((s/r)^12-(s/r)^6); s={mix}")
        f.addPerParticleParameter("s")
        f.addPerParticleParameter("e")
        f.setNonbondedMethod(mm.CustomNonbondedForce.CutoffPeriodic)
        for _ in range(n_mol):
            for a in range(n):
                f.addParticle([sig[a], eps[a]])
        for m in range(n_mol):
            for a in range(n):
                for b in range(a):
                    f.addExclusion(m * n + a, m * n + b)
    f.setCutoffDistance(CUT_NM)
    system.addForce(f)
    return mm.Context(
        system,
        mm.VerletIntegrator(0.001),
        mm.Platform.getPlatformByName("CPU"),
        {"Threads": "2"},
    )


def energy(ctx, x, box):
    ctx.setPeriodicBoxVectors(*np.diag(box))
    ctx.setPositions(x)
    e = ctx.getState(getEnergy=True).getPotentialEnergy()
    return e.value_in_unit(unit.kilojoule_per_mole)


def tail(c6, c12, n_mol, volume):
    """Standard tail energy per molecule for a uniform liquid beyond the cut-off."""
    rho = n_mol / volume
    return 2 * np.pi * rho * (c12 / (9 * CUT_NM**9) - c6 / (3 * CUT_NM**3))


def main():
    doc = json.loads((Path(sys.argv[1]) / "system.json").read_text())
    (mol,) = doc["molecule_types"].values()
    types = doc["forcefield"]["atom_types"]
    role, n_mol = roles(mol), doc["components"][0]["count"]
    lj = [types[a["type"]] for a in mol["atoms"]]
    sig = np.array([t["sigma_nm"] for t in lj])
    eps = np.array([t["epsilon_kjmol"] for t in lj])
    q = np.array([a["charge_e"] for a in mol["atoms"]])
    models = {"M1": (sig, eps, q, "geometric")}
    for name, table in (("TraPPE-UA", TRAPPE), ("GAFF2", GAFF2)):
        s, e, c = np.array([table[r] for r in role]).T
        models[name] = (s, e, c, "Lorentz-Berthelot")

    models["M1's LJ, RESP charges"] = (sig, eps, np.array([RESP_Q[r] for r in role]), "geometric")
    # diagnostic: M1 with each methyl group's charge put on its carbon, as in a united-atom model
    lumped = q.copy()
    for b in mol["bonds"]:
        i, j = b["atoms"] if isinstance(b, dict) else b[:2]
        for h, c in ((i, j), (j, i)):
            if role[h] == "H":
                lumped[c] += q[h]
                lumped[h] = 0.0
    models["M1, methyl charge on C"] = (sig, eps, lumped, "geometric")

    with h5py.File(os.environ["TRAJ"], "r") as fh:
        g = fh["particles/all/position"]
        t = g["time"][()]
        pick = [int(np.argmin(abs(t - p))) for p in TIMES_PS]
        x = np.array([g["value"][i] for i in pick], dtype=float)
        boxes = np.array([fh["particles/all/box/edges/value"][i] for i in pick], dtype=float)
    if boxes.ndim == 3:
        boxes = np.array([np.diag(b) for b in boxes])
    n = len(role)
    whole = x.reshape(len(x), n_mol, n, 3)
    whole = whole - boxes[:, None, None] * np.round(
        (whole - whole[:, :, :1]) / boxes[:, None, None]
    )

    out = {"frames_ps": [float(t[i]) for i in pick], "density_g_L": 0.0, "models": {}}
    mass = sum(a["mass_amu"] for a in mol["atoms"]) * n_mol
    out["density_g_L"] = float(np.mean(mass * 1.66053906892 / boxes.prod(axis=1)))
    for name, (s, e, c, rule) in models.items():
        c6, c12 = sums(s, e, rule)
        mu = np.linalg.norm(np.einsum("a,fmax->fmx", c, whole), axis=-1) * 48.0320471
        row = {
            "atoms": {r: [float(s[i]), float(e[i]), float(c[i])] for i, r in enumerate(role)},
            "rule": rule,
            "sum_C6": c6,
            "sum_C12": c12,
            "dipole_D_mean": float(mu.mean()),
            "dipole_D_rms": float(np.sqrt((mu**2).mean())),
        }
        parts = {}
        for kind in ("lj", "coulomb"):
            if kind == "coulomb" and not c.any():
                continue
            ctx = context(s, e, c, rule, n_mol, boxes[0], kind == "coulomb")
            u = []
            for xf, box in zip(whole, boxes, strict=True):
                v = energy(ctx, xf.reshape(-1, 3), box) / n_mol
                u.append(v + (tail(c6, c12, n_mol, box.prod()) if kind == "lj" else 0.0))
            parts[kind] = [float(np.mean(u)), float(np.std(u, ddof=1) / np.sqrt(len(u)))]
        row["u_kJ_mol"] = parts
        if len(parts) == 2:
            row["minus_u_plus_RT"] = RT - parts["lj"][0] - parts["coulomb"][0]
        if name == "GAFF2":
            row["dipole_D_mean"] = row["dipole_D_rms"] = None
        out["models"][name] = row
    (HERE / "dmc_models.json").write_text(json.dumps(out, indent=1) + "\n")
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
