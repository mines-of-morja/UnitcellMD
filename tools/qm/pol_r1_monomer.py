"""POL-R1 monomer QM: conformer minima, ESP for RESP, M06-2X polarizability by finite field, MBIS
volume ratios, free-atom polarizabilities. Design: docs/design/POL-R1-qm-inputs.md §2 (merged #57).

Runs in the Psi4 image with simple-dftd3 (tools/qm/Dockerfile.d3), through run_psi4.sh:

    UCMD_PSI4_IMAGE=ucmd-psi4:1.9.1-d3 bash tools/qm/run_psi4.sh tools/qm/pol_r1_monomer.py \
        minima --species EC --out tools/qm/results/r1_minima_EC.json [--checks]
    ... pol_r1_monomer.py free-atoms --out tools/qm/results/r1_free_atoms.json
    ... pol_r1_monomer.py snapshots --species EC --snapshots FILE.json --out tools/qm/results/r1_snapshots_EC.json

`minima`, per conformer start of tools/qm/r1_inputs/<species>.json (each step saved; a requeued
job resumes after the last saved step):
1. geometry: B3LYP5-D3(BJ)/def2-SVP (§2.1; Psi4's B3LYP-D3(BJ) parameters on B3LYP5, the VWN5
   flavour, as ORCA's B3LYP); `--no-d3` drops D3 (smoke tests in the plain image only);
2. deduplication: heavy-atom RMSD < 0.1 Å and |ΔE| < 1e-5 hartree;
3. descriptors at M06-2X/aug-cc-pVTZ, (99, 590) grid, centre of mass at the origin: energy,
   SCF dipole, MBIS charges and volume ratios at zero field; α by central differences at
   F = ±0.001 a.u. (6 SCF runs, each started from the zero-field orbitals);
4. ESP: B3LYP5/def2-TZVP at the Merz–Kollman points of two radius sets ("mk", H/C/N/O only, and
   "mantina2009" from qcelemental), at every unique minimum (the multi-conformer RESP of §2.2 needs
   them); the fit itself runs on the host (pol_r1_params.py).
With `--checks` (the B0 checks of §2.1/§2.3, on the lowest minimum): α at F = 0.002 a.u.;
B3LYP5 α by finite field against CPKS at aug-cc-pVTZ; the ESP also with Psi4's `b3lyp` (VWN-RPA).

`free-atoms`: α of the free atoms H, C, O, F, P (UKS, ground-state multiplicity as Psi4's MBIS
free-atom routine uses it) at the same level, averaged over the three field directions (§2.3:
only their ratios enter), and α of Li⁺ at M06-2X/aug-cc-pwCVTZ (§2.3, reported only).

`snapshots`: step 3 only, per snapshot geometry (§2.4, R1-M2).

Validation only, like the other tools here. No experimental number enters.
"""

from __future__ import annotations

import argparse
import json
import os
import platform
import sys
import tempfile
import time
from pathlib import Path

import numpy as np
import psi4

sys.path.insert(0, str(Path(__file__).resolve().parent))
import pol_r1_common as c

INPUTS = Path(__file__).resolve().parent / "r1_inputs"
GEOM_BASIS, ESP_BASIS, DESC_BASIS, LI_BASIS = "def2-svp", "def2-tzvp", "aug-cc-pvtz", "aug-cc-pwcvtz"
DESC_METHOD = "m06-2x"
GRID = {"dft_radial_points": 99, "dft_spherical_points": 590}
SCF_TIGHT = {"scf_type": "df", "e_convergence": 1e-10, "d_convergence": 1e-9}
DEDUP_RMSD_A, DEDUP_DE_HARTREE = 0.1, 1e-5
# SCF settings of the open-shell free atoms (numerics, no physics). With the density converged to
# 1e-9 the field runs of C (triplet, near-degenerate 2p) oscillate in some directions; at 1e-6 all
# six converge and ±F give dipoles equal and opposite to 1e-14 (smoke test 2026-12-12, def2-SVPD).
OPEN_SHELL_SCF = {"maxiter": 300, "d_convergence": 1e-6, "e_convergence": 1e-9}
# ground-state multiplicities of the free atoms (Hund), as in Psi4's free_atom_volumes table
FREE_ATOM_MULT = {"H": 2, "C": 3, "O": 3, "F": 2, "P": 4}


def b3lyp5_d3bj() -> dict:
    """B3LYP5 with Psi4's own D3(BJ) parameters for B3LYP (no number typed here)."""
    from psi4.driver.procrouting.dft import dft_builder as d

    return {"name": "B3LYP5-D3BJ", "xc_functionals": d.functionals["b3lyp5"]["xc_functionals"],
            "dispersion": d.functionals["b3lyp-d3bj"]["dispersion"]}  # fmt: skip


def set_opts(extra: dict) -> None:
    psi4.core.clean_options()
    psi4.set_options(SCF_TIGHT | extra)


def molecule(elements, xyz, charge: int, mult: int = 1, name: str = "m") -> psi4.core.Molecule:
    body = "\n".join(f"{e} {x:.10f} {y:.10f} {z:.10f}" for e, (x, y, z) in zip(elements, xyz, strict=True))
    return psi4.geometry(f"{charge} {mult}\n{body}\nunits angstrom\nsymmetry c1\nno_reorient\nno_com",
                         name=name)  # fmt: skip


def xyz_of(m: psi4.core.Molecule) -> np.ndarray:
    m.update_geometry()
    return np.asarray(m.geometry().np) * c.BOHR_ANGSTROM


def com_shifted(elements, xyz, charge, mult: int = 1) -> np.ndarray:
    m = molecule(elements, xyz, charge, mult)
    m.update_geometry()
    return np.asarray(xyz) - np.array([m.center_of_mass()[k] for k in range(3)]) * c.BOHR_ANGSTROM  # Vector3 has no end


def dipole(wfn) -> np.ndarray:
    v = wfn.variable("SCF DIPOLE")
    return np.asarray(v.np if hasattr(v, "np") else v, float).ravel()


# --- step 1: geometry --------------------------------------------------------------------------
def optimize(elements, xyz, charge, d3: bool) -> dict:
    t0 = time.time()
    set_opts({"basis": GEOM_BASIS, "geom_maxiter": 200, "d_convergence": 1e-8})
    m = molecule(elements, xyz, charge, name="opt")
    if d3:
        e = psi4.optimize("scf", dft_functional=b3lyp5_d3bj(), molecule=m)
    else:
        e = psi4.optimize("b3lyp5", molecule=m)
    psi4.core.clean()
    return {"level": f"{'b3lyp5-d3bj' if d3 else 'b3lyp5'}/{GEOM_BASIS}", "energy_hartree": float(e),
            "xyz_angstrom": xyz_of(m).round(8).tolist(), "wall_s": round(time.time() - t0, 1)}  # fmt: skip


# --- step 3: descriptors -----------------------------------------------------------------------
def finite_field_alpha(m, method: str, lam: float, restart: str, extra_opts: dict) -> dict:
    """α (a.u.) by central differences of the SCF dipole under perturb_dipole = ±λ e_b."""
    plus, minus = [], []
    for b in range(3):
        for sign, store in ((+1, plus), (-1, minus)):
            vec = [0.0, 0.0, 0.0]
            vec[b] = sign * lam
            set_opts(extra_opts | {"perturb_h": True, "perturb_with": "dipole", "perturb_dipole": vec})
            _, w = psi4.energy(method, molecule=m, return_wfn=True, restart_file=restart)
            store.append(dipole(w))
            psi4.core.clean()
    a = c.alpha_from_dipoles(np.array(plus), np.array(minus), lam)
    return {"alpha_au": a.tolist(), "field_au": lam,
            "A_angstrom3": float(np.trace(a) / 3 * c.ANGSTROM3_PER_BOHR3),
            "asymmetry_au": float(np.abs(a - a.T).max())}  # fmt: skip


def descriptors(elements, xyz, charge, workdir: Path, tag: str, basis: str | None = None,
                method: str = DESC_METHOD, mult: int = 1, lams=(c.FIELD_AU,), mbis=True) -> dict:  # fmt: skip
    t0 = time.time()
    basis = basis or DESC_BASIS  # read at call time: --desc-basis rebinds it
    x = com_shifted(elements, xyz, charge, mult)
    opts = {"basis": basis, "reference": "uks" if mult > 1 else "rks"} | GRID
    if mult > 1:  # open-shell free atoms: near-degenerate p shells oscillate under a field
        opts |= OPEN_SHELL_SCF
    set_opts(opts)
    m = molecule(elements, x, charge, mult, name=f"d_{tag}")
    restart = str(workdir / f"{tag}_zero")
    e, w = psi4.energy(method, molecule=m, return_wfn=True, write_orbitals=restart)
    mu = dipole(w)
    out = {"level": f"{method}/{basis}", "grid": [GRID["dft_radial_points"], GRID["dft_spherical_points"]],
           "energy_hartree": float(e), "dipole_au": mu.tolist(),
           "mu_debye": float(np.linalg.norm(mu) * c.DEBYE_PER_EBOHR),
           "dipole_origin": "centre of mass", "xyz_com_angstrom": x.round(8).tolist()}  # fmt: skip
    if mbis and len(elements) > 1:
        psi4.oeprop(w, "MBIS_VOLUME_RATIOS", "MBIS_CHARGES", title="MBIS")
        out["mbis_volume_ratios"] = np.asarray(w.array_variable("MBIS VOLUME RATIOS").np).ravel().tolist()
        out["mbis_charges"] = np.asarray(w.array_variable("MBIS CHARGES").np).ravel().tolist()
        out["mbis_free_atom_volumes"] = {k.split()[3]: v for k, v in w.scalar_variables().items()
                                         if k.startswith("MBIS FREE ATOM")}  # fmt: skip
    psi4.core.clean()
    out["finite_field"] = [finite_field_alpha(m, method, lam, restart + ".npy", opts) for lam in lams]
    out["alpha_au"] = out["finite_field"][0]["alpha_au"]
    out["A_angstrom3"] = out["finite_field"][0]["A_angstrom3"]
    out["wall_s"] = round(time.time() - t0, 1)
    set_opts({})
    return out


def cpks_alpha(elements, xyz, charge, method: str, basis: str) -> dict:
    t0 = time.time()
    set_opts({"basis": basis, "solver_convergence": 1e-8} | GRID)
    m = molecule(elements, com_shifted(elements, xyz, charge), charge, name="cpks")
    psi4.properties(method, molecule=m, properties=["DIPOLE_POLARIZABILITIES"])
    v = psi4.core.variables()
    a = np.array([[v[f"DIPOLE POLARIZABILITY {p}{q}"] for q in "XYZ"] for p in "XYZ"])
    psi4.core.clean()
    psi4.core.clean_variables()
    return {"level": f"{method}/{basis} CPKS", "alpha_au": a.tolist(),
            "A_angstrom3": float(np.trace(a) / 3 * c.ANGSTROM3_PER_BOHR3), "wall_s": round(time.time() - t0, 1)}  # fmt: skip


# --- step 4: ESP -------------------------------------------------------------------------------
def radii_sets(elements) -> dict[str, list[float]]:
    import qcelemental as qcel

    out = {"mantina2009": [float(qcel.vdwradii.get(e, units="angstrom")) for e in elements]}
    if all(e in c.MK_RADII_ANGSTROM for e in elements):
        out["mk"] = [c.MK_RADII_ANGSTROM[e] for e in elements]
    return out


def esp(elements, xyz, charge, workdir: Path, method: str = "b3lyp5", basis: str | None = None) -> dict:
    t0 = time.time()
    basis = basis or ESP_BASIS
    xyz = np.asarray(xyz)
    sets = {k: c.mk_points(xyz, r) for k, r in radii_sets(elements).items()}
    allpts = np.vstack(list(sets.values()))
    set_opts({"basis": basis})
    m = molecule(elements, xyz, charge, name="esp")
    _, w = psi4.energy(method, molecule=m, return_wfn=True)
    cwd = os.getcwd()
    os.chdir(workdir)
    try:
        np.savetxt("grid.dat", allpts, fmt="%.10f")  # Å, the molecule's input units
        psi4.oeprop(w, "GRID_ESP")
        v = np.loadtxt("grid_esp.dat")  # hartree/e
    finally:
        os.chdir(cwd)
    psi4.core.clean()
    out, k0 = {}, 0
    for name, pts in sets.items():
        out[name] = {"radii_angstrom": radii_sets(elements)[name], "points_angstrom": pts.round(6).tolist(),
                     "esp_au": v[k0:k0 + len(pts)].tolist()}  # fmt: skip
        k0 += len(pts)
    return {"level": f"{method}/{basis}", "xyz_angstrom": xyz.round(8).tolist(), "shells": list(c.MK_SHELLS),
            "density_per_A2": c.MK_DENSITY_PER_A2, "sets": out, "wall_s": round(time.time() - t0, 1)}  # fmt: skip


# --- drivers -----------------------------------------------------------------------------------
def provenance(args, threads: int) -> dict:
    return {"psi4": psi4.__version__, "image": os.environ.get("UCMD_PSI4_IMAGE"),
            "image_id": os.environ.get("UCMD_PSI4_IMAGE_ID"), "git_head": os.environ.get("UCMD_GIT_HEAD"),
            "git_dirty": os.environ.get("UCMD_GIT_DIRTY"), "threads": threads, "host": platform.node(),
            "argv": sys.argv[1:], "started": time.strftime("%Y-%m-%dT%H:%M:%S%z")}  # fmt: skip


def run_minima(args, save, res, workdir: Path) -> None:
    inp = json.loads((INPUTS / f"{args.species}.json").read_text())
    el, q = inp["elements"], inp["charge"]
    res.update({k: inp[k] for k in ("species", "charge", "elements", "names", "bonds")})
    res.setdefault("input_source", inp["source"])
    confs = res.setdefault("conformers", {})
    starts = [s for s in inp["starts"] if not args.conformers or s["conformer"] in args.conformers]
    if args.species == "Li":
        if "Li" not in confs:
            confs["Li"] = {"desc": descriptors(el, np.zeros((1, 3)), q, workdir, "li", basis=LI_BASIS, mbis=False)}
            save()
        res["unique"], res["lowest"] = ["Li"], "Li"
        save()
        return
    heavy = [i for i, e in enumerate(el) if e != "H"]
    for s in starts:  # 1: geometry
        cf = confs.setdefault(s["conformer"], {"start_xyz_angstrom": s["xyz_angstrom"]})
        if "opt" not in cf:
            cf["opt"] = optimize(el, s["xyz_angstrom"], q, not args.no_d3)
            save()
            print(args.species, s["conformer"], "opt", cf["opt"]["energy_hartree"], cf["opt"]["wall_s"], "s", flush=True)
    unique: list[str] = []  # 2: deduplicate, lowest geometry-level energy first
    for name in sorted((s["conformer"] for s in starts), key=lambda n: confs[n]["opt"]["energy_hartree"]):
        x = np.array(confs[name]["opt"]["xyz_angstrom"])
        dup = next((u for u in unique
                    if c.kabsch_rmsd(x[heavy], np.array(confs[u]["opt"]["xyz_angstrom"])[heavy]) < DEDUP_RMSD_A
                    and abs(confs[name]["opt"]["energy_hartree"] - confs[u]["opt"]["energy_hartree"]) < DEDUP_DE_HARTREE),
                   None)  # fmt: skip
        confs[name]["duplicate_of"] = dup
        if dup is None:
            unique.append(name)
    res["unique"] = unique
    res["dedup_rule"] = {"heavy_atom_rmsd_angstrom": DEDUP_RMSD_A, "de_hartree": DEDUP_DE_HARTREE}
    save()
    for name in unique:  # 3: descriptors
        cf = confs[name]
        if "desc" not in cf:
            cf["desc"] = descriptors(el, cf["opt"]["xyz_angstrom"], q, workdir, name.replace("-", "_"))
            save()
            print(args.species, name, "A", round(cf["desc"]["A_angstrom3"], 4), "mu", round(cf["desc"]["mu_debye"], 4),
                  cf["desc"]["wall_s"], "s", flush=True)  # fmt: skip
    e_desc = [confs[n]["desc"]["energy_hartree"] for n in unique]
    res["lowest"] = unique[int(np.argmin(e_desc))]
    res["boltzmann"] = {"T_K": c.T_BOLTZMANN_K, "energy_level": f"{DESC_METHOD}/{DESC_BASIS}",
                        "weights": dict(zip(unique, c.boltzmann_weights(e_desc), strict=True))}  # fmt: skip
    save()
    for name in unique:  # 4: ESP
        cf = confs[name]
        if "esp" not in cf:
            cf["esp"] = esp(el, cf["opt"]["xyz_angstrom"], q, workdir)
            save()
            print(args.species, name, "esp", cf["esp"]["wall_s"], "s", flush=True)
    if args.checks:
        low = confs[res["lowest"]]
        chk = res.setdefault("checks", {})
        x = low["opt"]["xyz_angstrom"]
        if "field_0.002" not in chk:
            d = descriptors(el, x, q, workdir, "chk2", lams=(c.FIELD_CHECK_AU,), mbis=False)
            chk["field_0.002"] = {"A_angstrom3": d["A_angstrom3"],
                                  "rel_change": d["A_angstrom3"] / low["desc"]["A_angstrom3"] - 1, "wall_s": d["wall_s"]}  # fmt: skip
            save()
        if "b3lyp5_ff_vs_cpks" not in chk:
            ff = descriptors(el, x, q, workdir, "chkb", method="b3lyp5", mbis=False)
            cp = cpks_alpha(el, x, q, "b3lyp5", DESC_BASIS)  # DESC_BASIS read at call time
            chk["b3lyp5_ff_vs_cpks"] = {"ff_A": ff["A_angstrom3"], "cpks_A": cp["A_angstrom3"],
                                        "rel_diff": ff["A_angstrom3"] / cp["A_angstrom3"] - 1,
                                        "wall_s": ff["wall_s"] + cp["wall_s"]}  # fmt: skip
            save()
        if "esp_b3lyp_vwn_rpa" not in chk:
            chk["esp_b3lyp_vwn_rpa"] = esp(el, x, q, workdir, method="b3lyp")
            save()


def run_free_atoms(args, save, res, workdir: Path) -> None:
    atoms = res.setdefault("atoms", {})
    for e in args.elements:
        if e in atoms:
            continue
        d = descriptors([e], np.zeros((1, 3)), 0, workdir, f"free_{e}", mult=FREE_ATOM_MULT[e], mbis=False)
        a = np.array(d["alpha_au"])
        d["multiplicity"] = FREE_ATOM_MULT[e]
        d["alpha_iso_au"] = float(np.trace(a) / 3)
        d["alpha_diag_au"] = np.diag(a).tolist()
        atoms[e] = d
        save()
        print("free atom", e, round(d["alpha_iso_au"], 4), "au", d["wall_s"], "s", flush=True)


def run_snapshots(args, save, res, workdir: Path) -> None:
    inp = json.loads((INPUTS / f"{args.species}.json").read_text())
    snaps = json.loads(args.snapshots.read_text())
    res.update({k: inp[k] for k in ("species", "charge", "elements", "names", "bonds")})
    res.setdefault("snapshot_source", snaps.get("source"))
    rows = res.setdefault("snapshots", {})
    for s in snaps["snapshots"]:
        if s["id"] in rows:
            continue
        rows[s["id"]] = {"origin": s.get("origin"), "desc": descriptors(inp["elements"], s["xyz_angstrom"],
                         inp["charge"], workdir, f"s{len(rows)}")}  # fmt: skip
        save()
        print(args.species, s["id"], round(rows[s["id"]]["desc"]["A_angstrom3"], 4), flush=True)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("step", choices=["minima", "free-atoms", "snapshots"])
    ap.add_argument("--species")
    ap.add_argument("--conformers", nargs="+")
    ap.add_argument("--elements", nargs="+", default=list(FREE_ATOM_MULT))
    ap.add_argument("--snapshots", type=Path)
    ap.add_argument("--checks", action="store_true")
    ap.add_argument("--no-d3", action="store_true", help="geometry without D3 (smoke tests only)")
    ap.add_argument("--desc-basis", help="override aug-cc-pVTZ (smoke tests only)")
    ap.add_argument("--esp-basis", help="override def2-TZVP (smoke tests only)")
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--threads", type=int, default=12)
    ap.add_argument("--memory", default="16 GB")
    ap.add_argument("--log-dir", type=Path, default=Path("tools/qm/out"))
    a = ap.parse_args()
    global DESC_BASIS, ESP_BASIS
    DESC_BASIS = a.desc_basis or DESC_BASIS
    ESP_BASIS = a.esp_basis or ESP_BASIS
    a.out = a.out.resolve()
    a.snapshots = a.snapshots.resolve() if a.snapshots else None
    a.log_dir = a.log_dir.resolve()
    a.log_dir.mkdir(parents=True, exist_ok=True)
    workdir = Path(tempfile.mkdtemp(prefix=f"{a.out.stem}_", dir=a.log_dir))
    os.chdir(workdir)  # Psi4's scratch files and grid files stay out of the repository
    psi4.set_num_threads(a.threads)
    psi4.set_memory(a.memory)
    psi4.core.set_output_file(str(a.log_dir / f"{a.out.stem}.out"), True)
    res = json.loads(a.out.read_text()) if a.out.exists() else {}
    res.setdefault("design", "docs/design/POL-R1-qm-inputs.md")
    res.setdefault("runs", []).append(provenance(a, a.threads))
    if a.desc_basis or a.esp_basis or a.no_d3:
        res["smoke"] = True

    def save() -> None:
        a.out.write_text(json.dumps(res, indent=1, ensure_ascii=False) + "\n")

    t0 = time.time()
    {"minima": run_minima, "free-atoms": run_free_atoms, "snapshots": run_snapshots}[a.step](a, save, res, workdir)
    res["runs"][-1]["wall_s"] = round(time.time() - t0, 1)
    save()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
