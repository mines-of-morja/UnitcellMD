"""Small new QM of the R1 diagnosis (README.md): the ESP in a continuum solvent, the MK point density, the geometry
without D3, and EC's response to fields and to a nearby point charge. Not a source of parameters.

    UCMD_PSI4_IMAGE=ucmd-psi4:1.9.1-d3 bash tools/qm/run_psi4.sh docs/research/r1-misses/probe_qm.py --threads 4

Geometry and points are those stored in tools/qm/results/r1_minima_<SP>.json (Merz-Kollman set). Each step is saved to
probe_qm.json when it ends. A step that would start after --budget-s is skipped and listed under "skipped".

1. gas_<SP>: B3LYP5/def2-TZVP, R1's ESP level: the check against the stored ESP, and RESP charges from 6 points per
   A^2 of the same wavefunction (stored: 1 per A^2).
2. pcm_<SP>: the same with PCMSolver's C-PCM, solvent water, Bondi radii x 1.2: the solute's own ESP and dipole.
   Water is the upper end of any solvent's polarization, not a claim about the paper.
3. probe_<name>, field_<axis>: B3LYP5/aug-cc-pVDZ, a charge of +-0.5 e at three places, and +-0.002 a.u. along x, y, z.
   Stored: the induced ESP, (V(+) - V(-))/2, and the energies.
4. nod3_EC: EC optimized at B3LYP5/def2-SVP without D3, then the ESP and RESP of step 1.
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
import psi4

HERE = Path(__file__).resolve().parent
QM = HERE.parents[2] / "tools" / "qm"
sys.path.insert(0, str(QM))
import pol_r1_common as c
import pol_r1_monomer as mono

RESP_BASIS, FIELD_AU, PROBE_E, DENSE = "aug-cc-pvdz", 0.002, 0.5, 6.0
PCM = """
Units = Angstrom
Medium { SolverType = CPCM
         Solvent = Water }
Cavity { RadiiSet = Bondi
         Type = GePol
         Scaling = True
         Area = 0.3
         Mode = Implicit }
"""


def grid_esp(w, pts) -> np.ndarray:
    np.savetxt("grid.dat", pts, fmt="%.10f")  # Å, the molecule's input units
    psi4.oeprop(w, "GRID_ESP")
    return np.loadtxt("grid_esp.dat")


def probes(el, bonds, x) -> dict[str, list[float]]:
    """Three places at 1.4 x the MK radius of their atom: beyond O(carbonyl), above C(carbonyl), beyond a ring O."""
    nb = c.neighbours(len(el), bonds)
    cc = next(i for i, e in enumerate(el) if e == "C" and sum(el[j] == "O" for j in nb[i]) == 3)
    oc = next(j for j in nb[cc] if len(nb[j]) == 1)
    oe = next(j for j in nb[cc] if j != oc)
    r = {e: c.MK_SHELLS[0] * v for e, v in c.MK_RADII_ANGSTROM.items()}

    def unit(v):
        return v / np.linalg.norm(v)

    a, b = nb[oe]
    normal = unit(np.cross(x[oc] - x[cc], x[oe] - x[cc]))
    return {"O_carbonyl": (x[oc] + r["O"] * unit(x[oc] - x[cc])).tolist(),
            "C_carbonyl": (x[cc] + r["C"] * normal).tolist(),
            "O_ether": (x[oe] + r["O"] * unit(2 * x[oe] - x[a] - x[b])).tolist()}  # fmt: skip


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--memory", default="4 GB")
    ap.add_argument("--budget-s", type=float, default=600)
    a = ap.parse_args()
    out = HERE / "probe_qm.json"
    res = json.loads(out.read_text()) if out.exists() else {"runs": [], "steps": {}}
    t0 = time.time()
    run = mono.provenance(a, a.threads)
    run.pop("host")
    res["runs"].append(run)
    res["skipped"] = []
    work = tempfile.mkdtemp()
    os.chdir(work)
    psi4.set_num_threads(a.threads)
    psi4.set_memory(a.memory)
    psi4.core.set_output_file("psi4.out", False)

    def step(name, fn):
        if name in res["steps"]:
            return
        if time.time() - t0 > a.budget_s:
            res["skipped"].append(name)
            return
        t = time.time()
        res["steps"][name] = fn() | {"wall_s": round(time.time() - t, 1)}
        run["wall_s"] = round(time.time() - t0, 1)
        out.write_text(json.dumps(res, ensure_ascii=False) + "\n")
        print(name, res["steps"][name]["wall_s"], "s", flush=True)

    def stored(sp):
        m = json.loads((QM / "results" / f"r1_minima_{sp}.json").read_text())
        e = m["conformers"][m["lowest"]]["esp"]
        return m, np.array(e["xyz_angstrom"]), np.array(e["sets"]["mk"]["points_angstrom"])

    def scf(m, x, basis, extra=None, pcm=False, **kw):
        mono.set_opts({"basis": basis} | (extra or {}))
        if pcm:  # after set_opts, which clears every option
            psi4.set_options({"pcm": True, "pcm_scf_type": "total"})
            psi4.pcm_helper(PCM)
        mol = mono.molecule(m["elements"], x, m["charge"], name="p")
        return psi4.energy("b3lyp5", molecule=mol, return_wfn=True, **kw)

    def mu(w):
        return float(np.linalg.norm(mono.dipole(w)) * c.DEBYE_PER_EBOHR)

    def resp(m, x, pts, v):
        return np.round(
            c.resp_two_stage(m["elements"], m["bonds"], [x], [pts], [v], m["charge"])["charges"], 6
        ).tolist()

    def esp_level(sp, pcm=False, x=None):
        m, x0, pts = stored(sp)
        radii = [c.MK_RADII_ANGSTROM[e] for e in m["elements"]]
        if x is None:
            x = x0
        else:
            pts = c.mk_points(x, radii)
        e, w = scf(m, x, mono.ESP_BASIS, pcm=pcm)
        dense = c.mk_points(x, radii, density=DENSE)
        v = grid_esp(w, np.vstack([pts, dense]))
        r = {"level": f"b3lyp5/{mono.ESP_BASIS}" + (", C-PCM water" if pcm else ""), "energy_hartree": e,
             "mu_debye": mu(w), "esp_au": v[: len(pts)].round(9).tolist(), "resp": resp(m, x, pts, v[: len(pts)]),
             "resp_dense": resp(m, x, dense, v[len(pts):]), "dense_points": len(dense)}  # fmt: skip
        psi4.core.clean()
        return r

    def no_d3():
        m, x, _ = stored("EC")
        o = mono.optimize(m["elements"], x, m["charge"], d3=False)
        y = np.array(o["xyz_angstrom"])
        r = esp_level("EC", x=y)
        r.pop("esp_au")
        return r | {"opt": o, "rmsd_to_stored_angstrom": c.kabsch_rmsd(x, y)}

    def response(m, x, pts, runs, info):
        es, vs = [], []
        for extra, kw in runs:
            e, w = scf(m, x, RESP_BASIS, extra, restart_file=str(Path(work) / "zero.npy"), **kw)
            es.append(e)
            vs.append(grid_esp(w, pts))
            psi4.core.clean()
        return info | {
            "energies_hartree": es,
            "induced_esp_au": ((vs[0] - vs[1]) / 2).round(10).tolist(),
        }

    for sp in ("EC", "DMC"):
        step(f"gas_{sp}", lambda sp=sp: esp_level(sp))
        step(f"pcm_{sp}", lambda sp=sp: esp_level(sp, pcm=True))

    m, x, pts = stored("EC")
    todo = [n for n in ("probe_O_carbonyl", "probe_C_carbonyl", "probe_O_ether", "field_x", "field_y", "field_z")
            if n not in res["steps"]]  # fmt: skip
    if todo:  # the zero-field orbitals start every response run; they are not kept between calls
        res["steps"].pop("zero_EC", None)

    def zero():
        e, w = scf(m, x, RESP_BASIS, write_orbitals=str(Path(work) / "zero"))
        r = {"level": f"b3lyp5/{RESP_BASIS}", "energy_hartree": e, "mu_debye": mu(w)}
        psi4.core.clean()
        return r

    step("zero_EC", zero)
    for name, pos in probes(m["elements"], m["bonds"], x).items():
        at = (np.array(pos) / c.BOHR_ANGSTROM).tolist()  # external_potentials takes bohr
        runs = [({}, {"external_potentials": [[s * PROBE_E, at]]}) for s in (1, -1)]
        step(f"probe_{name}", lambda runs=runs, pos=pos: response(
            m, x, pts, runs, {"position_angstrom": pos, "charge_e": PROBE_E}))  # fmt: skip
    for k, ax in enumerate("xyz"):
        lam = np.zeros(3)
        lam[k] = -FIELD_AU  # Psi4 adds +lambda.mu: the field is -lambda (design §2.3)
        runs = [
            (
                {"perturb_h": True, "perturb_with": "dipole", "perturb_dipole": (s * lam).tolist()},
                {},
            )
            for s in (1, -1)
        ]
        step(
            f"field_{ax}",
            lambda runs=runs, ax=ax: response(m, x, pts, runs, {"field_au": FIELD_AU, "axis": ax}),
        )
    step("nod3_EC", no_d3)
    for sp in ("EMC",):
        step(f"gas_{sp}", lambda sp=sp: esp_level(sp))
        step(f"pcm_{sp}", lambda sp=sp: esp_level(sp, pcm=True))
    out.write_text(json.dumps(res, ensure_ascii=False) + "\n")
    print("skipped", res["skipped"], "total", round(time.time() - t0, 1), "s")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
