"""AI-1: interaction-energy reference ladder for the ab initio route.

Runs inside the Psi4 image (tools/qm/Dockerfile), through tools/qm/run_psi4.sh:

    bash tools/qm/run_psi4.sh tools/qm/ai1_ladder.py s66 --ids 1 4 20 44 --out R.json
    bash tools/qm/run_psi4.sh tools/qm/ai1_ladder.py li \
        --mp2-json tools/qm/results/li_binding_mp2_aug-cc-pvtz.json --solvents EC DMC --out R.json

Plan and pass criteria, fixed before the runs: tools/qm/README.md, section "AI-1".

Every system is a dimer of two fragments at a fixed geometry. Per system:

- **cbs-cv** (README "AI-1c"): the same composite with Li in aug-cc-pwCVXZ and its 1s correlated.
- **cbs**, the S66 reference protocol (Řezáč, Riley, Hobza, J. Chem. Theory Comput. 7, 2427
  (2011)): every term counterpoise-corrected,
  E_int = E_HF(aQZ) + E_corl,MP2(CBS from aTZ, aQZ by Helgaker's X⁻³ formula)
          + [E_CCSD(T) − E_MP2](aDZ).
- **SAPT levels** (Psi4's SAPT module): sapt0/jun-cc-pVDZ (with sSAPT0 from the same run),
  sapt2+/aug-cc-pVDZ, sapt2+(3)dmp2/aug-cc-pVTZ. All components are stored.
- **AI-1b, SAPT(DFT)** (README "AI-1b"): saptdft-adz and saptdft-atz, PBE0 with Psi4's defaults
  (delta HF, hybrid kernel). The GRAC shift of each monomer is IP + ε_HOMO: the vertical IP by
  DF-CCSD(T)/aug-cc-pVTZ, Li aug-cc-pwCVTZ (RHF neutral, UHF cation), the HOMO from PBE0 in the
  SAPT basis. Both
  exchange-dispersion variants are stored: Psi4's fixed 0.770 and Disp20/Disp20,u.
  Amendment 2026-12-08 (README "AI-1b", "Faster IPs"): with `--ip fp` new IPs are focal-point
  values, DF-CCSD(T)/aug-cc-pVDZ + [DF-MP2/aug-cc-pVTZ − DF-MP2/aug-cc-pVDZ], used only after
  `ip-check` has shown them within 0.004 hartree of every IP computed directly. Bare Li⁺ keeps
  the direct IP (two electrons, seconds).
  Plausibility check (issue #118, README "AI-1b"): a run whose Disp20/Disp20,u lies outside
  `ai1_common.DISP_RATIO_RANGE` is saved with `invalid` and the reason, and the job then stops
  with exit code 1. A requeued job skips it like any finished level.

Frozen core throughout. A fragment without active electrons (bare Li⁺) gets its SCF energy in every
correlated method, as in li_binding_qm.py: Psi4 would otherwise correlate the Li⁺ 1s alone while it
stays frozen in the complex.

Energies are stored in kcal/mol (the unit of S66 and of the QM literature) and in kJ/mol (spec
units). Validation only, like the other tools here.
"""

from __future__ import annotations

import argparse
import json
import os
import sys
import time
from pathlib import Path

import psi4

sys.path.insert(0, str(Path(__file__).resolve().parent))
from ai1_common import (
    CORE_EPS,
    IP_CHECK_TOL_HARTREE,
    KCAL_IN_KJ,
    KJMOL_PER_HARTREE,
    active_electrons,
    flag_implausible_saptdft,
    focal_point,
    frozen_cores_except_li,
    grac_shift,
    helgaker_corl,
    ip_all_electron,
    ip_check,
    li_dimer_geometry,
)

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
SAPT_DFT_RUNS = {"saptdft-adz": "aug-cc-pvdz", "saptdft-atz": "aug-cc-pvtz"}
IP_BASIS = "aug-cc-pvtz"
IP_BASIS_LI = "aug-cc-pwcvtz"
# focal-point IPs (amendment 2026-12-08): CCSD(T) in the first basis, the MP2 increment to the second;
# per variant: (bases, bases for Li). "fp-vdz" drops the diffuse functions from the CCSD(T) step.
IP_FP = {
    "fp": (("aug-cc-pvdz", "aug-cc-pvtz"), ("aug-cc-pwcvdz", "aug-cc-pwcvtz")),
    "fp-vdz": (("cc-pvdz", "aug-cc-pvtz"), ("cc-pwcvdz", "aug-cc-pwcvtz")),
}
# The IP feeds only the GRAC shift, which needs ~1e-4 hartree (README, AI-1b: 0.004 hartree moves
# E_int by ~0.02 kcal/mol). UHF DF-CCSD of open-shell cations stalls near 1e-7 hartree and never
# meets the 1e-10 of BASE_OPTIONS (jobs j20261205-235040-2826, -a46b), so the CC step uses the
# occ module's own defaults; the SCF density stays at 1e-8.
IP_CONVERGENCE = {"e_convergence": 1e-6, "r_convergence": 1e-5, "cc_maxiter": 100}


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


def run_correlated(
    method: str, m: psi4.core.Molecule, want: list[str], frozen: int | None = None
) -> dict[str, float]:
    """Energies named in `want` (Psi4 variable names) for one species.

    frozen None: Psi4's frozen core; a species without active electrons (bare Li⁺) gets its SCF
    energy and zero correlation. frozen n (cbs-cv): exactly the n lowest orbitals are frozen,
    checked to be cores (below −5 hartree) with the next orbital above it."""
    psi4.core.clean()
    psi4.core.clean_variables()
    zs, charge = real_z_and_charge(m)
    if frozen is None and active_electrons(zs, charge) == 0:
        e = float(psi4.energy("scf", molecule=m))
        return {k: (0.0 if "CORRELATION" in k else e) for k in want}
    if frozen is not None:
        psi4.set_options({"freeze_core": False, "num_frozen_docc": frozen})
    _, wfn = psi4.energy(method, molecule=m, return_wfn=True)
    if frozen is not None:
        eps = wfn.epsilon_a().np
        if wfn.nfrzc() != frozen or any(eps[:frozen] > CORE_EPS) or eps[frozen] < CORE_EPS:
            raise RuntimeError(f"frozen orbitals are not the cores: nfrzc {wfn.nfrzc()}, eps "
                               f"{eps[: frozen + 2]}")  # fmt: skip
    return {k: float(psi4.variable(k)) for k in want}


def interaction(per_species: dict[str, dict[str, float]], key: str) -> float:
    return per_species["AB"][key] - per_species["A"][key] - per_species["B"][key]


def cbs(dimer: psi4.core.Molecule, cv: bool = False, steps: tuple[str, ...] = ("q", "t", "d")) -> dict:
    """The S66 composite. cv (level cbs-cv, README "AI-1c"): Li carries aug-cc-pwCVXZ and its 1s
    is correlated; only the other atoms' cores are frozen.

    steps: the basis steps to run (POL-R1, li_scan.py): ("q", "t") is `mp2cbs-cv`, HF/aQZ plus
    the MP2 correlation extrapolated aTZ/aQZ; ("d",) the δCCSD(T)/aDZ term alone. Only the full
    composite carries a total `e_int_kcalmol`."""
    parts: dict[str, float] = {}
    walls: dict[str, float] = {}
    sp = species(dimer)
    frozen = {n: frozen_cores_except_li(real_z_and_charge(m)[0]) for n, m in sp.items()}

    def basis(x: str, opts: dict) -> None:
        set_opts(opts | ({} if cv else {"basis": f"aug-cc-pv{x}z"}))
        if cv:
            psi4.basis_helper(f"assign aug-cc-pv{x}z\nassign Li aug-cc-pwcv{x}z", name=f"cv{x}z")

    def run(method: str, keys: list[str]) -> dict:
        return {
            n: run_correlated(method, m, keys, frozen[n] if cv else None) for n, m in sp.items()
        }

    mp2_keys = ["SCF TOTAL ENERGY", "MP2 CORRELATION ENERGY"]
    for x in [x for x in ("q", "t") if x in steps]:
        t0 = time.time()
        basis(x, {"scf_type": "df", "mp2_type": "df"})
        res = run("mp2", mp2_keys)
        parts[f"corl_mp2_aug-cc-pv{x}z"] = interaction(res, "MP2 CORRELATION ENERGY")
        if x == "q":
            parts["hf_aug-cc-pvqz"] = interaction(res, "SCF TOTAL ENERGY")
        walls[f"aug-cc-pv{x}z"] = round(time.time() - t0, 1)
    if "d" in steps:
        t0 = time.time()
        basis("d", {"scf_type": "pk", "mp2_type": "conv", "qc_module": "fnocc"})
        cc_keys = ["MP2 TOTAL ENERGY", "CCSD(T) TOTAL ENERGY"]
        res = run("ccsd(t)", cc_keys)
        parts["delta_ccsdt_aug-cc-pvdz"] = interaction(res, "CCSD(T) TOTAL ENERGY") - interaction(
            res, "MP2 TOTAL ENERGY"
        )
        walls["aug-cc-pvdz ccsd(t)"] = round(time.time() - t0, 1)
    out: dict = {"parts_kcalmol": {k: kcal(v) for k, v in parts.items()}, "wall_s": walls}
    if "q" in steps and "t" in steps:
        corl = helgaker_corl(
            parts["corl_mp2_aug-cc-pvtz"], parts["corl_mp2_aug-cc-pvqz"], 3, 4
        )  # fmt: skip
        out["parts_kcalmol"]["corl_mp2_cbs"] = kcal(corl)
        mp2cbs = parts["hf_aug-cc-pvqz"] + corl
        out["mp2cbs_kcalmol"] = kcal(mp2cbs)
        if "d" in steps:
            total = mp2cbs + parts["delta_ccsdt_aug-cc-pvdz"]
            out = {
                "e_int_kcalmol": kcal(total),
                "e_int_kjmol": round(total * KJMOL_PER_HARTREE, 4),
                "parts_kcalmol": out["parts_kcalmol"],
                "wall_s": walls,
            }
    if cv:
        out["basis"] = "aug-cc-pVXZ, Li aug-cc-pwCVXZ"
        out["frozen_orbitals"] = frozen
    return out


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


def monomer_string(m: psi4.core.Molecule, charge: int, multiplicity: int) -> str:
    """A fragment's real atoms (Å) as a standalone Psi4 geometry with the given charge."""
    atoms = m.save_string_xyz().splitlines()[1:]  # drop Psi4's "charge multiplicity" line
    return "\n".join(
        [f"{charge} {multiplicity}", *atoms, "units angstrom", "symmetry c1", "no_reorient",
         "no_com"]
    )  # fmt: skip


def vertical_ip(frag: psi4.core.Molecule) -> dict:
    """Vertical IP (hartree) of a closed-shell fragment at its geometry in the dimer:
    DF-CCSD(T)/aug-cc-pVTZ (Li: aug-cc-pwCVTZ), RHF neutral and UHF cation (occ module). Frozen core unless the cation
    has no valence electron left (Li⁺); a one-electron cation gets its UHF energy, which is exact
    in the basis."""
    zs, charge = real_z_and_charge(frag)
    fc = not ip_all_electron(zs, charge)
    t0 = time.time()
    e = {}
    for label, q, mult, ref in (("neutral", charge, 1, "rhf"), ("cation", charge + 1, 2, "uhf")):
        psi4.core.clean()
        psi4.core.clean_variables()
        m = psi4.geometry(monomer_string(frag, q, mult))
        set_opts({"basis": IP_BASIS, "reference": ref, "scf_type": "df", "qc_module": "occ",
                  "cc_type": "df", "freeze_core": fc} | IP_CONVERGENCE)  # fmt: skip
        if 3 in zs:  # the Li 1s pair needs core-correlating functions (README, AI-1c)
            psi4.basis_helper(f"assign {IP_BASIS}\nassign Li {IP_BASIS_LI}", name="ip_li_cv")
        e[label] = float(psi4.energy("scf" if sum(zs) - q == 1 else "ccsd(t)", molecule=m))
    return {
        "ip_hartree": e["cation"] - e["neutral"],
        "method": f"DF-CCSD(T)/{IP_BASIS}{f' (Li {IP_BASIS_LI})' if 3 in zs else ''}, RHF/UHF, "
        f"frozen core {fc}",
        "e_hartree": e,
        "wall_s": round(time.time() - t0, 1),
    }


def _state_energy(frag: psi4.core.Molecule, q: int, mult: int, ref: str, zs: list[int],
                  basis: str, basis_li: str, method: str) -> float:  # fmt: skip
    """Total energy (hartree) of one charge state of a fragment, frozen core; SCF if one electron
    is left."""
    psi4.core.clean()
    psi4.core.clean_variables()
    m = psi4.geometry(monomer_string(frag, q, mult))
    set_opts({"basis": basis, "reference": ref, "scf_type": "df", "qc_module": "occ",
              "cc_type": "df", "mp2_type": "df", "freeze_core": True} | IP_CONVERGENCE)  # fmt: skip
    if 3 in zs:
        psi4.basis_helper(f"assign {basis}\nassign Li {basis_li}", name=f"ip_li_{basis_li}")
    return float(psi4.energy("scf" if sum(zs) - q == 1 else method, molecule=m))


def vertical_ip_fp(frag: psi4.core.Molecule, variant: str = "fp") -> dict:
    """Vertical IP (hartree) as a focal point: E = CCSD(T)/aDZ + [MP2/aTZ − MP2/aDZ] for the RHF
    neutral and the UHF cation (Li in aug-cc-pwCVXZ). Bare Li⁺, whose cation has no valence
    electron, keeps the direct DF-CCSD(T)/aug-cc-pwCVTZ IP of `vertical_ip` (two electrons)."""
    zs, charge = real_z_and_charge(frag)
    if ip_all_electron(zs, charge):
        return vertical_ip(frag)
    (dz, tz), (dz_li, tz_li) = IP_FP[variant]
    t0 = time.time()
    parts = {}
    for label, q, mult, ref in (("neutral", charge, 1, "rhf"), ("cation", charge + 1, 2, "uhf")):
        parts[label] = {
            "ccsd(t)_small": _state_energy(frag, q, mult, ref, zs, dz, dz_li, "ccsd(t)"),
            "mp2_small": _state_energy(frag, q, mult, ref, zs, dz, dz_li, "mp2"),
            "mp2_large": _state_energy(frag, q, mult, ref, zs, tz, tz_li, "mp2"),
        }
    e = {
        k: focal_point(v["ccsd(t)_small"], v["mp2_small"], v["mp2_large"]) for k, v in parts.items()
    }
    li = f" (Li {dz_li}/{tz_li})" if 3 in zs else ""
    return {
        "ip_hartree": e["cation"] - e["neutral"],
        "variant": variant,
        "method": f"focal point: DF-CCSD(T)/{dz} + [DF-MP2/{tz} - DF-MP2/{dz}]{li}, RHF/UHF, "
        "frozen core True",
        "e_hartree": e,
        "parts_hartree": parts,
        "wall_s": round(time.time() - t0, 1),
    }


def pbe0_homo(frag: psi4.core.Molecule, basis: str) -> float:
    """HOMO energy (hartree) of PBE0 without asymptotic correction, fragment in its own basis."""
    psi4.core.clean()
    m = psi4.geometry(monomer_string(frag, frag.molecular_charge(), 1))
    set_opts({"basis": basis, "scf_type": "df"})
    _, wfn = psi4.energy("pbe0", molecule=m, return_wfn=True)
    return float(wfn.epsilon_a().np[wfn.nalpha() - 1])


def grac_shifts(row: dict, dimer: psi4.core.Molecule, basis: str, ip_cache: dict, save,
                ip_fn=None) -> list:  # fmt: skip
    """GRAC shifts (hartree) of fragments A and B for `basis`, stored in row["grac"]. IPs are
    computed once per fragment geometry (ip_cache) and saved at once: they are the costly part."""
    out = []
    for i, name in ((1, "A"), (2, "B")):
        frag = dimer.extract_subsets(i)
        g = row.setdefault("grac", {}).setdefault(name, {"homo_hartree": {}, "shift_hartree": {}})
        key = monomer_string(frag, frag.molecular_charge(), 1)
        if "ip" not in g:
            g["ip"] = ip_cache.get(key) or (ip_fn or vertical_ip)(frag)
            save()
        ip_cache[key] = g["ip"]
        if basis not in g["shift_hartree"]:
            homo = pbe0_homo(frag, basis)
            g["homo_hartree"][basis] = homo
            g["shift_hartree"][basis] = grac_shift(g["ip"]["ip_hartree"], homo)
            save()
        out.append(g["shift_hartree"][basis])
    return out


def saptdft(dimer: psi4.core.Molecule, run: str, shift_a: float, shift_b: float) -> dict:
    basis = SAPT_DFT_RUNS[run]
    psi4.core.clean()
    psi4.core.clean_variables()
    set_opts({"basis": basis, "scf_type": "df", "sapt_dft_grac_shift_a": shift_a,
              "sapt_dft_grac_shift_b": shift_b})  # fmt: skip
    t0 = time.time()
    psi4.energy("sapt(dft)", molecule=dimer)
    wall = round(time.time() - t0, 1)
    v = {k: float(x) for k, x in psi4.core.scalar_variables().items()}
    # Psi4's default: Exch-Disp20,r = 0.770 Exch-Disp20,u. The variant scales by the ratio of
    # coupled to uncoupled dispersion instead (Psi4's "DISP" scheme), which has no fitted number.
    exch_disp_ratio = v["DISP20"] / v["DISP20,U"] * v["EXCH-DISP20,U"]
    total = v["SAPT TOTAL ENERGY"]
    out = {
        "basis": basis,
        "grac_shift_hartree": {"A": shift_a, "B": shift_b},
        "exch_disp_fixed_scale": psi4.core.get_option("SAPT", "SAPT_DFT_EXCH_DISP_FIXED_SCALE"),
        "variables_kcalmol": {k: kcal(x) for k, x in v.items() if "SAPT" in k or "DISP" in k},
        "wall_s": wall,
        "e_int_kcalmol": kcal(total),
        "disp_scheme_e_int_kcalmol": kcal(total - v["EXCH-DISP20,R"] + exch_disp_ratio),
    }
    for term in ("ELST", "EXCH", "IND", "DISP"):
        out[term.lower() + "_kcalmol"] = kcal(v[f"SAPT {term} ENERGY"])
    out["disp_scheme_disp_kcalmol"] = kcal(v["DISP20"] + exch_disp_ratio)
    flag_implausible_saptdft(out, v["DISP20"], v["DISP20,U"])  # issue #118
    return out


def saptdft_retry(dimer: psi4.core.Molecule, run: str, shift_a: float, shift_b: float) -> dict:
    """saptdft, run once more if it fails with numpy's "SVD did not converge".

    With bare Li⁺ as monomer A, every SAPT(DFT) run prints "Intel MKL ERROR: Parameter 2 was
    incorrect on entry to DORGQR", and one run in six (Li⁺ DMC, aug-cc-pVTZ, job a557, 2026-12-08)
    failed in the FDDS dispersion (np.linalg.pinv of R_A). The same input, run again,
    succeeded (2026-12-09). Psi4 and its numerics stay unchanged; a second failure propagates.
    A run that does not crash can still be wrong (issue #118): `saptdft` marks it `invalid`
    when Disp20/Disp20,u is implausible, and `main` stops after saving it. That is not retried:
    all 8 Li⁺ runs collapsed, so a repeat would most likely collapse again.
    """
    import numpy as np

    try:
        return saptdft(dimer, run, shift_a, shift_b)
    except np.linalg.LinAlgError as exc:
        print(f"{run}: {exc}; running it once more", flush=True)
        out = saptdft(dimer, run, shift_a, shift_b)
        out["attempts"] = 2
        out["first_attempt_error"] = f"LinAlgError: {exc}"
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
        geo = li_dimer_geometry(row["complex_xyz"], row.get("partner_charge", 0))
        meta = {
            "name": f"Li+ {solvent}",
            "geometry_source": f"{mp2_json.name}: MP2/aug-cc-pVTZ complex minimum ({row['start']})",
            "mp2_atz_e_int_cp_kcalmol": row["e_int_cp_at_complex_kcalmol"],
        }
        out.append((f"Li-{solvent}", geo, meta))
    return out


def run_ip_check(refs: list[Path], out: Path, variant: str = "fp") -> int:
    """README AI-1b, "Faster IPs": the focal-point IP of every fragment that already has a direct
    DF-CCSD(T)/aug-cc-pVTZ IP in `refs`, against that IP. Exit code 1 unless all lie within
    IP_CHECK_TOL_HARTREE. Bare Li⁺ is skipped: it keeps the direct IP."""
    pairs = []
    for ref in refs:
        for row in json.loads(ref.read_text()):
            for i, name in ((1, "A"), (2, "B")):
                ip = row.get("grac", {}).get(name, {}).get("ip")
                if not ip or not ip["method"].startswith("DF-CCSD(T)/aug-cc-pvtz"):
                    continue
                tag = row["system"].replace("-", "_").replace("+", "p")
                frag = psi4.geometry(row["geometry"], name=tag).extract_subsets(i)
                if ip_all_electron(*real_z_and_charge(frag)):
                    continue
                fp = vertical_ip_fp(frag, variant)
                pairs.append({"name": f"{row['system']} {name}", "fp": fp["ip_hartree"],
                              "ref": ip["ip_hartree"], "fp_wall_s": fp["wall_s"],
                              "ref_wall_s": ip.get("wall_s"),
                              "fp_method": fp["method"]})  # fmt: skip
                d = pairs[-1]["fp"] - pairs[-1]["ref"]
                print(pairs[-1]["name"], f"{d:+.5f} hartree", f"{fp['wall_s']} s", flush=True)
    res = ip_check(pairs, IP_CHECK_TOL_HARTREE)
    res["criterion"] = "README AI-1b, Faster IPs (fixed 2026-12-08, before the check ran)"
    res["variant"] = variant
    out.write_text(json.dumps(res, indent=1, ensure_ascii=False) + "\n")
    print("ip-check", "pass" if res["pass"] else "FAIL", res["max_abs_diff_hartree"], flush=True)
    return 0 if res["pass"] else 1


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("set", choices=["s66", "li", "ip-check"])
    ap.add_argument("--ids", nargs="+", default=["1", "4", "20", "44"], help="S66 entries")
    ap.add_argument("--mp2-json", type=Path, help="li_binding_qm.py result with complex_xyz")
    ap.add_argument("--solvents", nargs="+", default=["EC", "DMC"])
    ap.add_argument("--levels", nargs="+", default=["cbs", *SAPT_LEVELS],
                    choices=["cbs", "cbs-cv", *SAPT_LEVELS, *SAPT_DFT_RUNS])  # fmt: skip
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--ip", choices=["direct", *IP_FP], default="direct",
                    help="new IPs: direct DF-CCSD(T)/aug-cc-pVTZ or the focal point (README AI-1b)")  # fmt: skip
    ap.add_argument("--ip-check-json", type=Path, help="with --ip fp: a passing ip-check result")
    ap.add_argument("--ref", nargs="+", type=Path, default=[],
                    help="ip-check: result files that hold direct IPs")  # fmt: skip
    ap.add_argument("--threads", type=int, default=16)
    ap.add_argument("--memory", default="20 GB")
    ap.add_argument(
        "--log-dir", type=Path, default=Path("tools/qm/out"), help="Psi4 output (ignored)"
    )
    args = ap.parse_args()
    if args.ip in IP_FP and args.set != "ip-check":
        check = json.loads(args.ip_check_json.read_text()) if args.ip_check_json else {}
        if not check.get("pass") or check.get("variant", "fp") != args.ip:
            ap.error(f"--ip {args.ip} needs --ip-check-json of a passing ip-check of that variant")
    args.ref = [r.resolve() for r in args.ref]
    args.out = args.out.resolve()
    args.mp2_json = args.mp2_json.resolve() if args.mp2_json else None
    args.log_dir = args.log_dir.resolve()

    psi4.set_num_threads(args.threads)
    psi4.set_memory(args.memory)
    args.log_dir.mkdir(parents=True, exist_ok=True)
    # Psi4 writes psi.<pid>.clean and timer.dat into the working directory: keep them in the
    # ignored log directory, not in the repository root.
    os.chdir(args.log_dir)
    psi4.core.set_output_file(str(args.log_dir / f"{args.out.stem}.out"), True)
    if args.set == "ip-check":
        sys.exit(run_ip_check(args.ref, args.out, "fp" if args.ip == "direct" else args.ip))
    if args.set == "s66":
        systems = s66_dimers(args.ids)
    else:
        if args.mp2_json is None:
            ap.error("li needs --mp2-json")
        systems = li_dimers(args.mp2_json, args.solvents)

    results = json.loads(args.out.read_text()) if args.out.exists() else []
    done = {(r["system"], lvl) for r in results for lvl in r["levels"]}
    ip_cache = {}

    def save() -> None:
        args.out.write_text(json.dumps(results, indent=1, ensure_ascii=False) + "\n")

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
            if level in ("cbs", "cbs-cv"):
                row["levels"][level] = cbs(dimer, cv=level == "cbs-cv")
            elif level in SAPT_DFT_RUNS:
                ip_fn = (lambda f: vertical_ip_fp(f, args.ip)) if args.ip in IP_FP else vertical_ip
                shifts = grac_shifts(row, dimer, SAPT_DFT_RUNS[level], ip_cache, save, ip_fn)
                row["levels"][level] = saptdft_retry(dimer, level, *shifts)
            else:
                row["levels"][level] = sapt(dimer, level)
            save()
            print(key, level, row["levels"][level]["e_int_kcalmol"], flush=True)
            invalid = row["levels"][level].get("invalid")
            if invalid:  # saved with its values and the flag; a person looks before anything else
                sys.exit(f"{key} {level}: {invalid}")


if __name__ == "__main__":
    main()
