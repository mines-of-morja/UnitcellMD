"""Small QM diagnostic of the Li+ curves' tail (README.md §6): a +1 e point charge at the scan's Li+ positions, not a source
of parameters, and no Li+ calculation. Written after the fit had missed.

    UCMD_PSI4_IMAGE=ucmd-psi4:1.9.1-d3 bash tools/qm/run_psi4.sh studies/2026-12-31_r1-li-fit/tail_qm.py --threads 4

For EC, EMC, DMC, VC and the PF6- face, one step each, saved when it ends:
- esp_complex: B3LYP5/def2-TZVP (the level of R1's charges) ESP of the partner alone, at its geometry in the Li+ complex, at every Li+
  position of the radial scan. Times +1 e this is the electrostatic energy of a point charge with the unpolarized partner.
- esp_free: the same at the geometry the charges were fitted at (r1_minima, the conformer superposed with the smallest heavy-atom RMSD).
- induction: B3LYP5/aug-cc-pVDZ, E(partner in the field of +1 e at offset +2.00 A) - E(partner) - ESP there.
A step that would start after --budget-s is skipped and listed.
"""

from __future__ import annotations

import argparse
import json
import os
import sys
import tempfile
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
QM = HERE.parents[1] / "tools" / "qm"
sys.path.insert(0, str(QM))
import pol_r1_common as c

SPECIES = {"EC": "EC", "EMC": "EMC", "DMC": "DMC", "VC": "VC", "PF6FACE": "PF6"}
INDUCTION_BASIS = "aug-cc-pvdz"
KCAL_PER_HARTREE = c.KJMOL_PER_HARTREE / 4.184


def scan(name: str):
    """Elements, partner geometry (Å), Li+ positions (Å) and offsets of the radial scan."""
    doc = json.loads((QM / "results" / f"r1_li_scan_{name}.json").read_text())
    pts = sorted((p for p in doc["points"] if p["orientation"] == "radial"), key=lambda p: p["offset_angstrom"])

    def block(text):
        rows = [ln.split() for ln in text.splitlines()]
        rows = [t for t in rows if len(t) == 4 and t[0][0].isalpha()]
        return [t[0].capitalize() for t in rows], np.array([[float(v) for v in t[1:]] for t in rows])

    el, x = block(pts[0]["geometry"].split("--")[1])
    li = np.array([block(p["geometry"].split("--")[0])[1][0] for p in pts])
    return el, x, li, [p["offset_angstrom"] for p in pts]


def superpose(x: np.ndarray, y: np.ndarray, heavy: np.ndarray):
    """Rotation r and shift such that y @ r + t lies on x (heavy atoms, same order); and the RMSD."""
    cx, cy = x[heavy].mean(0), y[heavy].mean(0)
    u, _, vt = np.linalg.svd((y[heavy] - cy).T @ (x[heavy] - cx))
    d = np.diag([1.0, 1.0, np.sign(np.linalg.det(u @ vt))])
    r = u @ d @ vt
    z = (y - cy) @ r + cx
    return z, float(np.sqrt(((z[heavy] - x[heavy]) ** 2).sum(1).mean()))


def free_partner(m: dict, el: list[str], x: np.ndarray):
    """(heavy-atom RMSD, conformer, geometry in the scan's order and frame) of the closest R1 minimum."""
    heavy = np.array([e != "H" for e in el])
    best = None
    for conf in m["unique"]:
        y = np.array(m["conformers"][conf]["esp"]["xyz_angstrom"])
        for perm in orders(m["elements"], m["bonds"], el, x):
            z, rmsd = superpose(x, y[perm], heavy)
            if best is None or rmsd < best[0] - 1e-9:
                best = (rmsd, conf, z)
    return best


def main() -> int:
    import pol_r1_monomer as mono
    import psi4  # only here: r1_li.py imports the geometry functions on the host

    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--memory", default="3 GB")
    ap.add_argument("--budget-s", type=float, default=540)
    ap.add_argument("--species", nargs="+", default=list(SPECIES))
    a = ap.parse_args()
    out = HERE / "result" / "tail_qm.json"
    res = json.loads(out.read_text()) if out.exists() else {"runs": [], "steps": {}}
    t0 = time.time()
    run = mono.provenance(a, a.threads)
    run.pop("host", None)
    res["runs"].append(run)
    res["skipped"] = []
    os.chdir(tempfile.mkdtemp())
    psi4.set_num_threads(a.threads)
    psi4.set_memory(a.memory)
    psi4.core.set_output_file("psi4.out", False)

    def esp(w, pts):
        np.savetxt("grid.dat", pts, fmt="%.10f")
        psi4.oeprop(w, "GRID_ESP")
        return np.atleast_1d(np.loadtxt("grid_esp.dat")) * KCAL_PER_HARTREE

    def scf(el, x, q, basis, **kw):
        mono.set_opts({"basis": basis})
        return psi4.energy("b3lyp5", molecule=mono.molecule(el, x, q, name="p"), return_wfn=True, **kw)

    def step(key, fn):
        if key in res["steps"]:
            return
        if time.time() - t0 > a.budget_s:
            res["skipped"].append(key)
            return
        t = time.time()
        res["steps"][key] = fn() | {"wall_s": round(time.time() - t, 1)}
        psi4.core.clean()
        run["wall_s"] = round(time.time() - t0, 1)
        out.write_text(json.dumps(res, indent=1, ensure_ascii=False) + "\n")
        print(key, res["steps"][key]["wall_s"], "s", flush=True)

    for name in a.species:
        el, x, li, offsets = scan(name)
        m = json.loads((QM / "results" / f"r1_minima_{SPECIES[name]}.json").read_text())
        q = m["charge"]

        def complex_esp(el=el, x=x, li=li, q=q, offsets=offsets):
            e, w = scf(el, x, q, mono.ESP_BASIS)
            return {"level": f"b3lyp5/{mono.ESP_BASIS}", "offsets_angstrom": offsets, "energy_hartree": e,
                    "e_point_charge_kcalmol": esp(w, li).round(4).tolist()}  # fmt: skip

        def free_esp(el=el, x=x, li=li, q=q, m=m, offsets=offsets):
            rmsd, conf, z = free_partner(m, el, x)
            e, w = scf(el, z, q, mono.ESP_BASIS)
            return {"level": f"b3lyp5/{mono.ESP_BASIS}", "conformer": conf, "heavy_rmsd_angstrom": rmsd,
                    "offsets_angstrom": offsets, "energy_hartree": e,
                    "e_point_charge_kcalmol": esp(w, li).round(4).tolist()}  # fmt: skip

        def induction(el=el, x=x, li=li, q=q, offsets=offsets):
            e0, w = scf(el, x, q, INDUCTION_BASIS)
            v = float(esp(w, li[-1:])[0])
            at = (li[-1] / c.BOHR_ANGSTROM).tolist()  # external_potentials takes bohr
            e1, _ = scf(el, x, q, INDUCTION_BASIS, external_potentials=[[1.0, at]])
            total = (e1 - e0) * KCAL_PER_HARTREE
            return {"level": f"b3lyp5/{INDUCTION_BASIS}", "offset_angstrom": offsets[-1], "total_kcalmol": round(total, 4),
                    "e_point_charge_kcalmol": round(v, 4), "induction_kcalmol": round(total - v, 4)}  # fmt: skip

        step(f"{name}.esp_complex", complex_esp)
        step(f"{name}.esp_free", free_esp)
        step(f"{name}.induction", induction)
    return 0


def orders(el_a, bonds_a, el_b, x_b):
    """Every atom order of the free molecule (template) that matches the scan's partner: elements and bond graph."""
    d = np.linalg.norm(x_b[:, None] - x_b[None], axis=2)
    hh = np.array([e == "H" for e in el_b])
    bond = (d < 1.9) & ~np.eye(len(el_b), dtype=bool) & ~(hh[:, None] & hh[None])
    nb = c.neighbours(len(el_a), bonds_a)
    out: list[list[int]] = []

    def place(k, used):  # used[k] = template atom at partner index k
        if k == len(el_b):
            out.append(list(used))
            return
        for t in range(len(el_a)):
            if t in used or el_a[t] != el_b[k] or len(nb[t]) != int(bond[k].sum()):
                continue
            if all((used[j] in nb[t]) == bool(bond[k, j]) for j in range(k)):
                place(k + 1, [*used, t])

    place(0, [])
    return [np.array(o) for o in out]


if __name__ == "__main__":
    raise SystemExit(main())
