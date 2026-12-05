"""AI-1: interaction-energy reference ladder for the ab initio route.

Runs inside the Psi4 image (tools/qm/Dockerfile), through tools/qm/run_psi4.sh:

    bash tools/qm/run_psi4.sh tools/qm/ai1_ladder.py s66 --ids 1 4 20 44 --out R.json
    bash tools/qm/run_psi4.sh tools/qm/ai1_ladder.py li \
        --mp2-json tools/qm/results/li_binding_mp2_aug-cc-pvtz.json --solvents EC DMC --out R.json

Plan and pass criteria, fixed before the runs: tools/qm/README.md, section "AI-1".

Every system is a dimer of two fragments at a fixed geometry. Per system:

- **cbs**, the S66 reference protocol (Řezáč, Riley, Hobza, J. Chem. Theory Comput. 7, 2427
  (2011)): every term counterpoise-corrected,
  E_int = E_HF(aQZ) + E_corl,MP2(CBS from aTZ, aQZ by Helgaker's X⁻³ formula)
          + [E_CCSD(T) − E_MP2](aDZ).
- **SAPT levels** (Psi4's SAPT module): sapt0/jun-cc-pVDZ (with sSAPT0 from the same run),
  sapt2+/aug-cc-pVDZ, sapt2+(3)dmp2/aug-cc-pVTZ. All components are stored.

Frozen core throughout. A fragment without active electrons (bare Li⁺) gets its SCF energy in every
correlated method, as in li_binding_qm.py: Psi4 would otherwise correlate the Li⁺ 1s alone while it
stays frozen in the complex.

Energies are stored in kcal/mol (the unit of S66 and of the QM literature) and in kJ/mol (spec
units). Validation only, like the other tools here.
"""

from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

import psi4

sys.path.insert(0, str(Path(__file__).resolve().parent))
from ai1_common import KCAL_IN_KJ, KJMOL_PER_HARTREE, active_electrons, helgaker_corl

KCALMOL_PER_HARTREE = KJMOL_PER_HARTREE / KCAL_IN_KJ
DATABASES = Path(psi4.__file__).resolve().parents[4] / "share" / "psi4" / "databases"
S66_CITATION = (
    "Řezáč, Riley, Hobza, J. Chem. Theory Comput. 7, 2427 (2011), doi 10.1021/ct2002946; "
    "geometry and BIND value read from Psi4 1.9.1 share/psi4/databases/S66.py"
)
SAPT_LEVELS = {
    "sapt0": ("sapt0", "jun-cc-pvdz"),
    "sapt2+": ("sapt2+", "aug-cc-pvdz"),
    "sapt2+(3)dmp2": ("sapt2+(3)dmp2", "aug-cc-pvtz"),
}


# options common to every calculation; each block starts from Psi4's defaults plus these
BASE_OPTIONS = {"freeze_core": True, "e_convergence": 1e-10, "d_convergence": 1e-8}


def set_opts(extra: dict) -> None:
    """Reset all options to Psi4's defaults, then set BASE_OPTIONS and `extra`."""
    psi4.core.clean_options()
    psi4.set_options(BASE_OPTIONS | extra)


def kcal(e_hartree: float) -> float:
    return round(e_hartree * KCALMOL_PER_HARTREE, 4)


def real_z_and_charge(m: psi4.core.Molecule) -> tuple[list[int], int]:
    zs = [round(m.Z(i)) for i in range(m.natom()) if m.Z(i) > 0]
    return zs, m.molecular_charge()


def species(dimer: psi4.core.Molecule) -> dict[str, psi4.core.Molecule]:
    """The dimer and each fragment in the full dimer basis (counterpoise)."""
    return {"AB": dimer, "A": dimer.extract_subsets(1, 2), "B": dimer.extract_subsets(2, 1)}


def run_correlated(method: str, m: psi4.core.Molecule, want: list[str]) -> dict[str, float]:
    """Energies named in `want` (Psi4 variable names) for one species; correlation 0 without
    active electrons."""
    psi4.core.clean()
    psi4.core.clean_variables()
    zs, charge = real_z_and_charge(m)
    if active_electrons(zs, charge) == 0:
        e = float(psi4.energy("scf", molecule=m))
        return {k: (0.0 if "CORRELATION" in k else e) for k in want}
    psi4.energy(method, molecule=m)
    return {k: float(psi4.variable(k)) for k in want}


def interaction(per_species: dict[str, dict[str, float]], key: str) -> float:
    return per_species["AB"][key] - per_species["A"][key] - per_species["B"][key]


def cbs(dimer: psi4.core.Molecule) -> dict:
    parts: dict[str, float] = {}
    walls: dict[str, float] = {}
    mp2_keys = ["SCF TOTAL ENERGY", "MP2 CORRELATION ENERGY"]
    for basis in ("aug-cc-pvqz", "aug-cc-pvtz"):
        t0 = time.time()
        set_opts({"basis": basis, "scf_type": "df", "mp2_type": "df"})
        res = {n: run_correlated("mp2", m, mp2_keys) for n, m in species(dimer).items()}
        parts[f"corl_mp2_{basis}"] = interaction(res, "MP2 CORRELATION ENERGY")
        if basis == "aug-cc-pvqz":
            parts["hf_aug-cc-pvqz"] = interaction(res, "SCF TOTAL ENERGY")
        walls[basis] = round(time.time() - t0, 1)
    t0 = time.time()
    set_opts({"basis": "aug-cc-pvdz", "scf_type": "pk", "mp2_type": "conv", "qc_module": "fnocc"})
    cc_keys = ["MP2 TOTAL ENERGY", "CCSD(T) TOTAL ENERGY"]
    res = {n: run_correlated("ccsd(t)", m, cc_keys) for n, m in species(dimer).items()}
    parts["delta_ccsdt_aug-cc-pvdz"] = interaction(res, "CCSD(T) TOTAL ENERGY") - interaction(
        res, "MP2 TOTAL ENERGY"
    )
    walls["aug-cc-pvdz ccsd(t)"] = round(time.time() - t0, 1)
    corl = helgaker_corl(
        parts["corl_mp2_aug-cc-pvtz"], parts["corl_mp2_aug-cc-pvqz"], 3, 4
    )  # fmt: skip
    total = parts["hf_aug-cc-pvqz"] + corl + parts["delta_ccsdt_aug-cc-pvdz"]
    return {
        "e_int_kcalmol": kcal(total),
        "e_int_kjmol": round(total * KJMOL_PER_HARTREE, 4),
        "parts_kcalmol": {k: kcal(v) for k, v in parts.items()} | {"corl_mp2_cbs": kcal(corl)},
        "wall_s": walls,
    }


def sapt(dimer: psi4.core.Molecule, level: str) -> dict:
    method, basis = SAPT_LEVELS[level]
    psi4.core.clean()
    psi4.core.clean_variables()
    set_opts({"basis": basis, "scf_type": "df"})
    t0 = time.time()
    psi4.energy(method, molecule=dimer)
    variables = {
        k: kcal(float(v))
        for k, v in psi4.core.variables().items()
        if "SAPT" in k and k.endswith("ENERGY")
    }
    out = {"basis": basis, "variables_kcalmol": variables, "wall_s": round(time.time() - t0, 1)}
    out["e_int_kcalmol"] = variables["SAPT TOTAL ENERGY"]
    for term in ("ELST", "EXCH", "IND", "DISP"):
        out[term.lower() + "_kcalmol"] = variables[f"SAPT {term} ENERGY"]
    if level == "sapt0":
        out["ssapt0_e_int_kcalmol"] = variables["SSAPT0 TOTAL ENERGY"]
    return out


def s66_dimers(ids: list[str]) -> list[tuple[str, str, dict]]:
    sys.path.insert(0, str(DATABASES))
    from psi4.driver import qcdb

    sys.modules.setdefault("qcdb", qcdb)
    import S66

    out = []
    for i in ids:
        key = f"S66-{i}"
        geo = S66.GEOS[f"{key}-dimer"].create_psi4_string_from_molecule()
        meta = {
            "name": S66.TAGL[key].strip(),
            "reference_kcalmol": S66.BIND[key],
            "reference_source": S66_CITATION,
        }
        out.append((key, geo, meta))
    return out


def li_dimers(mp2_json: Path, solvents: list[str]) -> list[tuple[str, str, dict]]:
    rows = json.loads(mp2_json.read_text())
    out = []
    for solvent in solvents:
        hits = [r for r in rows if f"_{solvent.upper()}_" in r["start"].upper()]
        if len(hits) != 1:
            raise ValueError(f"{mp2_json}: {len(hits)} rows for {solvent}, expected 1")
        row = hits[0]
        atoms = [ln.split() for ln in row["complex_xyz"].splitlines()[1:] if ln.strip()]
        if atoms[0][0] != "Li":
            raise ValueError(f"{solvent}: the first atom must be Li")
        line = "{:2s} {:>16s} {:>16s} {:>16s}".format
        geo = "\n".join(
            ["1 1", line(*atoms[0]), "--", "0 1", *[line(*a) for a in atoms[1:]],
             "units angstrom", "symmetry c1", "no_reorient", "no_com"]
        )  # fmt: skip
        meta = {
            "name": f"Li+ {solvent}",
            "geometry_source": f"{mp2_json.name}: MP2/aug-cc-pVTZ complex minimum ({row['start']})",
            "mp2_atz_e_int_cp_kcalmol": row["e_int_cp_at_complex_kcalmol"],
        }
        out.append((f"Li-{solvent}", geo, meta))
    return out


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("set", choices=["s66", "li"])
    ap.add_argument("--ids", nargs="+", default=["1", "4", "20", "44"], help="S66 entries")
    ap.add_argument("--mp2-json", type=Path, help="li_binding_qm.py result with complex_xyz")
    ap.add_argument("--solvents", nargs="+", default=["EC", "DMC"])
    ap.add_argument("--levels", nargs="+", default=["cbs", *SAPT_LEVELS])
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--threads", type=int, default=16)
    ap.add_argument("--memory", default="20 GB")
    ap.add_argument(
        "--log-dir", type=Path, default=Path("tools/qm/out"), help="Psi4 output (ignored)"
    )
    args = ap.parse_args()

    psi4.set_num_threads(args.threads)
    psi4.set_memory(args.memory)
    args.log_dir.mkdir(parents=True, exist_ok=True)
    psi4.core.set_output_file(str(args.log_dir / f"{args.out.stem}.out"), True)
    if args.set == "s66":
        systems = s66_dimers(args.ids)
    else:
        if args.mp2_json is None:
            ap.error("li needs --mp2-json")
        systems = li_dimers(args.mp2_json, args.solvents)

    results = json.loads(args.out.read_text()) if args.out.exists() else []
    done = {(r["system"], lvl) for r in results for lvl in r["levels"]}
    for key, geo, meta in systems:
        row = next((r for r in results if r["system"] == key), None)
        if row is None:
            row = {"system": key, **meta, "geometry": geo, "levels": {},
                   "psi4": psi4.__version__, "freeze_core": True}  # fmt: skip
            results.append(row)
        for level in args.levels:
            if (key, level) in done:
                continue  # resume: a requeued job skips what it already wrote
            dimer = psi4.geometry(geo, name=key.replace("-", "_").replace("+", "p"))
            row["levels"][level] = cbs(dimer) if level == "cbs" else sapt(dimer, level)
            args.out.write_text(json.dumps(results, indent=1, ensure_ascii=False) + "\n")
            print(key, level, row["levels"][level]["e_int_kcalmol"], flush=True)


if __name__ == "__main__":
    main()
