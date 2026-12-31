"""Way B: normal modes from the simulated package through OpenMM (tools/oracle builds the System), and E1 (constants).

    package_modes.py REPO PACKAGE.ucsys a_modes.json OUT.json          (tools/oracle/.venv)

One molecule of each species, no cutoff, Reference platform (double). Hessian: central differences of the forces (1e-5 nm).
- E2: the minimum reached from way A's geometry, compared mode by mode with way A.
- Conformers: every DMC and EMC of the stored frame (first MAX_START) is minimised on its own; the minima are grouped by energy.
"""

from __future__ import annotations

import json
import sys
import tempfile
from pathlib import Path

import numpy as np
import openmm as mm

from modes import MOLECULES, modes, terms

MAX_START = 60
KJ_NM2 = 1e24  # kJ/mol/nm^2/(g/mol) in s^-2


def one_molecule(doc: dict, name: str, x_nm: np.ndarray, out: Path) -> None:
    d = dict(doc, components=[{"molecule_type": name, "count": 1}], molecule_types={name: doc["molecule_types"][name]},
             cell_nm=None, periodicity=[False] * 3, atom_count=len(x_nm))  # fmt: skip
    out.mkdir(parents=True, exist_ok=True)
    (out / "system.json").write_text(json.dumps(d))
    np.save(out / "positions.npy", x_nm)


class Molecule:
    def __init__(self, oracle, path: Path):
        self.top = oracle.load_topology(path)
        self.context = mm.Context(oracle.molecular_system(self.top), mm.VerletIntegrator(0.001), mm.Platform.getPlatformByName("Reference"))
        self.m = self.top.masses_amu

    def grad(self, x):
        self.context.setPositions(x)
        return -np.asarray(self.context.getState(getForces=True).getForces(asNumpy=True)._value).ravel()

    def energy(self, x):
        self.context.setPositions(x)
        return self.context.getState(getEnergy=True).getPotentialEnergy()._value

    def hess(self, x, h=1e-5):
        n = x.size
        out = np.zeros((n, n))
        for a in range(n):
            d = np.zeros(n)
            d[a] = h
            out[a] = (self.grad(x + d.reshape(-1, 3)) - self.grad(x - d.reshape(-1, 3))) / (2 * h)
        return 0.5 * (out + out.T)

    def relax(self, x):
        self.context.setPositions(x)
        mm.LocalEnergyMinimizer.minimize(self.context, 0.01, 2000)
        x = np.asarray(self.context.getState(getPositions=True).getPositions(asNumpy=True)._value)
        for _ in range(60):
            g, h = self.grad(x), self.hess(x)
            if np.abs(g).max() < 1e-5:
                return x, h
            w, v = np.linalg.eigh(h)
            k = np.abs(w) > 1e-6 * np.abs(w).max()
            s = -v[:, k] @ ((v[:, k].T @ g) / np.abs(w[k]))
            x = x + (s * min(1.0, 0.005 / np.abs(s).max())).reshape(-1, 3)
        raise RuntimeError(f"no minimum, |g| {np.abs(g).max():.1e}")


def constants_check(doc: dict) -> dict:
    """k(package) / (2 K(printed) 4.184 [100]) and the same for r0, theta0: E1."""
    out = {}
    for name in doc["molecule_types"]:
        if name not in MOLECULES:
            continue
        t, mt = terms(MOLECULES[name]), doc["molecule_types"][name]
        rows = {"bond_k": [], "bond_r0": [], "angle_k": [], "angle_t0": []}
        b = {tuple(sorted(q["atoms"])): q["params"] for q in mt["bonds"]}
        for i, j, k, r0 in t["bonds"]:
            p = b.pop(tuple(sorted((i, j))))
            rows["bond_k"].append(p["k_kjmol_nm2"] / (2 * k * 418.4))
            rows["bond_r0"].append(p["r0_nm"] / (0.1 * r0))
        a = {(min(q["atoms"][::2]), q["atoms"][1], max(q["atoms"][::2])): q["params"] for q in mt["angles"]}
        for i, j, k, kk, t0 in t["angles"]:
            p = a.pop((min(i, k), j, max(i, k)))
            rows["angle_k"].append(p["k_kjmol_rad2"] / (2 * kk * 4.184))
            rows["angle_t0"].append(p["theta0_deg"] / np.degrees(t0))
        assert not a and not b, (name, a, b)
        out[name] = {k: [min(v), max(v)] for k, v in rows.items()}
        out[name]["mass"] = [x["mass_amu"] for x in mt["atoms"]]
    return out


def main() -> int:
    repo, pkg, a_json, out_json = map(Path, sys.argv[1:5])
    sys.path.insert(0, str(repo / "tools/oracle"))
    import oracle

    doc = json.loads((pkg / "system.json").read_text())
    way_a = json.loads(a_json.read_text())["molecules"]
    x_all = np.load(pkg / "positions.npy")
    res = {"constants_ratio": constants_check(doc), "species": {}}
    for k, v in res["constants_ratio"].items():
        print("E1", k, {q: np.round(r, 7).tolist() for q, r in v.items() if q != "mass"})
    offset = 0
    with tempfile.TemporaryDirectory() as tmp:
        for comp in doc["components"]:
            name, count = comp["molecule_type"], comp["count"]
            n = len(doc["molecule_types"][name]["atoms"])
            block = x_all[offset : offset + n * count].reshape(count, n, 3)
            offset += n * count
            if name not in MOLECULES:
                continue
            one_molecule(doc, name, np.array(way_a[name]["x_A"]) / 10, Path(tmp) / name)
            mol = Molecule(oracle, Path(tmp) / name)
            x, h = mol.relax(np.array(way_a[name]["x_A"]) / 10)
            nu, vec = modes(h, mol.m, KJ_NM2)
            d = nu[6:] - np.array(way_a[name]["nu_cm1"])[6:]
            if name + "_lpg" in way_a:
                y, hy = mol.relax(np.array(way_a[name + "_lpg"]["x_A"]) / 10)
                d2 = modes(hy, mol.m, KJ_NM2)[0][6:] - np.array(way_a[name + "_lpg"]["nu_cm1"])[6:]
                print(f"E2 {name}, improper in LigParGen's atom order: B - A max {np.abs(d2).max():.4f} cm-1")
                res.setdefault("b_minus_a_lpg_order_cm1", {})[name] = d2.tolist()
            print(
                f"E2 {name}: {len(d)} modes, B - A max {np.abs(d).max():.4f} cm-1; ratio {np.mean(nu[6:] / np.array(way_a[name]['nu_cm1'])[6:]):.7f}"
            )
            conf = {}
            for x0 in block[:MAX_START] if name in ("DMC", "EMC") else block[:5]:
                y, hy = mol.relax(x0 - x0.mean(0))
                e = mol.energy(y)
                key = next((q for q in conf if abs(q - e) < 0.02), None)
                if key is None:
                    nuy, vy = modes(hy, mol.m, KJ_NM2)
                    conf[e] = {"energy_kjmol": e, "count": 1, "nu_cm1": nuy.tolist(), "vectors": vy.round(6).tolist(), "x_nm": y.tolist()}
                else:
                    conf[key]["count"] += 1
            conf = sorted(conf.values(), key=lambda q: -q["count"])
            print("   minima from the liquid frame:", [(q["count"], round(q["energy_kjmol"] - mol.energy(x), 2)) for q in conf])
            res["species"][name] = {"nu_cm1": nu.tolist(), "vectors": vec.round(6).tolist(), "x_nm": x.tolist(), "masses": mol.m.tolist(),
                                    "b_minus_a_cm1": d.tolist(), "conformers": conf}  # fmt: skip
    out_json.write_text(json.dumps(res))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
