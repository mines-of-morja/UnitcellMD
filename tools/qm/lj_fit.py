"""Per-atom-type Lennard-Jones (sigma, epsilon) from QM dimer curves (layer 0, roadmap R5).

The fit of the R5/R6 design note (docs/design/R5-R6-qm-nonbonded-and-drude.md §2e, ADR 0024
draft): the QM interaction energies of dimers.py (route (c), dispersion-corrected DFT; SAPT
cross-check later) minus the gas-phase Coulomb energy of the fixed point charges (R3 resp.py
JSON or the builder TOML) are fitted with 12-6 Lennard-Jones on atom types, under the OPLS
geometric mixing rule sigma_ij = sqrt(sigma_i sigma_j), epsilon_ij = sqrt(epsilon_i
epsilon_j) (ucmd-builder .../opls-aa-carbonates/set.toml: combination_rule = "geometric";
OPLS-AA: Jorgensen, Maxwell, Tirado-Rives, JACS 118, 11225 (1996) [to be ledgered]). Only
intermolecular terms are fitted; intramolecular LJ (1-4 and beyond) is unchanged from the
force field. The fit is simultaneous over all dimer families with shared atom types — single
dimer curves underdetermine per-type (sigma, epsilon) (design note §2e, "known trap").

    python lj_fit.py --scan dimers_EC_EC.json --scan dimers_EC_EMC.json \
        --toml EC=EC.toml --toml EMC=EMC.toml --resp EC=EC_resp.json \
        --kt-weight 5.0 --out lj_fit.json

Coulomb energy: computed in Hartree atomic units, where the Coulomb constant is exactly 1:
E = sum_{i in A, j in B} q_i q_j / r_ij [hartree], r in bohr (E_h = k_e e^2 / a0 by
definition; CODATA 2018, spec/units.md). Equivalently k_e e^2 N_A = 332.0637 kcal mol^-1
Å^-1 e^-2 (k_e = 8.9875517923e9 N m^2 C^-2, e = 1.602176634e-19 C exact, N_A =
6.02214076e23 exact, CODATA 2018).

Fit units: sigma in Å, epsilon in kcal/mol (the output also carries nm and kJ/mol for the
builder). The parameters are fitted in the log, so sigma and epsilon stay positive.

Weights [mine, to be decided]: w_i = min(1, exp(-E_QM,i / kT_w)) — strongly repulsive points
(E_QM >> 0) are down-weighted, bound points keep weight 1. kT_w is exposed (--kt-weight,
default 5 kcal/mol [mine]). Types in --fixed TYPE=SIGMA_ANG,EPS_KCAL are held at the given
values. Parameter uncertainties come from the Jacobian at the solution: cov = s^2 (J^T J)^-1
with s^2 = RSS/(n - p), transformed from the fitted log-parameters by the delta method.

Runs on the host; needs numpy and scipy (scipy.optimize.least_squares), no Psi4.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import time
import tomllib
from pathlib import Path

import numpy as np

# CODATA 2018 (spec/units.md): bohr radius 5.29177210903e-11 m; hartree 4.3597447222071e-18 J;
# N_A 6.02214076e23 /mol
ANGSTROM_PER_BOHR = 0.529177210903
BOHR_PER_ANGSTROM = 1.0 / ANGSTROM_PER_BOHR
KJMOL_PER_HARTREE = 4.3597447222071e-18 * 6.02214076e23 / 1e3
KCAL_IN_KJ = 4.184  # thermochemical calorie (exact)
KCALMOL_PER_HARTREE = KJMOL_PER_HARTREE / KCAL_IN_KJ
# k_e e^2 N_A in kcal mol^-1 Å e^-2 (CODATA 2018): the a.u. identity E_h/a0 written out
COULOMB_KCAL_MOL_ANG = KCALMOL_PER_HARTREE * ANGSTROM_PER_BOHR  # 332.0637

# weight temperature of the repulsive-point down-weighting [mine, to be decided]
DEFAULT_KT_WEIGHT_KCAL = 5.0

FORMAT = "ucmd-lj-fit"
FORMAT_VERSION = 1


def coulomb_energy_hartree(xyz_a_ang, xyz_b_ang, q_a, q_b) -> float:
    """Gas-phase point-charge Coulomb energy between the monomers, hartree.

    In Hartree atomic units the Coulomb constant is exactly 1: E = sum q_i q_j / r_ij with
    r in bohr (E_h = k_e e^2 / a0 by definition, CODATA 2018).
    """
    xa = np.asarray(xyz_a_ang, dtype=float) * BOHR_PER_ANGSTROM
    xb = np.asarray(xyz_b_ang, dtype=float) * BOHR_PER_ANGSTROM
    qa = np.asarray(q_a, dtype=float)
    qb = np.asarray(q_b, dtype=float)
    if xa.ndim != 2 or xa.shape[1] != 3 or xb.ndim != 2 or xb.shape[1] != 3:
        raise ValueError(f"xyz must be (N, 3), got {xa.shape} and {xb.shape}")
    if qa.shape != (len(xa),) or qb.shape != (len(xb),):
        raise ValueError(f"charges must be ({len(xa)},) and ({len(xb)},)")
    d = np.linalg.norm(xa[:, None, :] - xb[None, :, :], axis=2)
    if float(d.min()) < 1e-8:
        raise ValueError("two atoms of the dimer sit on each other")
    return float(np.sum(qa[:, None] * qb[None, :] / d))


def coulomb_energy_kcal(xyz_a_ang, xyz_b_ang, q_a, q_b) -> float:
    """The same in kcal/mol (COULOMB_KCAL_MOL_ANG = 332.0637 kcal mol^-1 Å e^-2)."""
    return coulomb_energy_hartree(xyz_a_ang, xyz_b_ang, q_a, q_b) * KCALMOL_PER_HARTREE


def lj_energy_kcal(xyz_a_ang, xyz_b_ang, types_a, types_b, params) -> float:
    """Intermolecular 12-6 Lennard-Jones energy of one dimer, kcal/mol.

    params maps the atom type to (sigma_ang, epsilon_kcal); mixed pairs follow the OPLS
    geometric rule sigma_ij = sqrt(sigma_i sigma_j), epsilon_ij = sqrt(epsilon_i epsilon_j).
    """
    xa = np.asarray(xyz_a_ang, dtype=float)
    xb = np.asarray(xyz_b_ang, dtype=float)
    sa = np.array([params[t][0] for t in types_a], dtype=float)
    ea = np.array([params[t][1] for t in types_a], dtype=float)
    sb = np.array([params[t][0] for t in types_b], dtype=float)
    eb = np.array([params[t][1] for t in types_b], dtype=float)
    sig = np.sqrt(sa[:, None] * sb[None, :])
    eps = np.sqrt(ea[:, None] * eb[None, :])
    r = np.linalg.norm(xa[:, None, :] - xb[None, :, :], axis=2)
    if float(r.min()) < 1e-8:
        raise ValueError("two atoms of the dimer sit on each other")
    sr6 = (sig / r) ** 6
    return float(np.sum(4.0 * eps * (sr6 * sr6 - sr6)))


def repulsion_weights(e_qm_kcal, kt_weight_kcal: float) -> np.ndarray:
    """w_i = min(1, exp(-E_QM,i / kT_w)) [mine, to be decided]: weight 1 at and below zero
    interaction energy, exponential down-weighting of the repulsive points."""
    if kt_weight_kcal <= 0:
        raise ValueError(f"kt_weight_kcal must be positive, got {kt_weight_kcal}")
    e = np.asarray(e_qm_kcal, dtype=float)
    return np.minimum(1.0, np.exp(-np.maximum(e, 0.0) / float(kt_weight_kcal)))


def read_resp_charges(path) -> dict:
    """Charges and elements of a resp.py JSON (format ucmd-resp-charges v1)."""
    data = json.loads(Path(path).read_text(encoding="utf-8"))
    if data.get("format") != "ucmd-resp-charges" or data.get("format_version") != 1:
        raise ValueError(
            f"{path}: not a ucmd-resp-charges v1 file "
            f"({data.get('format')} v{data.get('format_version')})"
        )
    return {
        "elements": [str(e) for e in data["elements"]],
        "charges": [float(q) for q in data["charges"]],
        "atom_names": data.get("atom_names"),
    }


def read_builder_ff(path) -> dict:
    """Atom names, elements, charges, LJ atom types and the [lj] table of a builder molecule
    TOML (ucmd-builder forcefields/*.toml). LJ converted from nm, kJ/mol to Å, kcal/mol. The
    builder is not modified; this only reads its format."""
    data = tomllib.loads(Path(path).read_text(encoding="utf-8"))
    atoms = data["atoms"]
    lj = data.get("lj", {})
    return {
        "names": [str(a["name"]) for a in atoms],
        "elements": [str(a["element"]).capitalize() for a in atoms],
        "charges": [float(a["charge"]) for a in atoms],
        "types": [str(a["type"]) for a in atoms],
        "lj": {t: (10.0 * float(v["sigma"]), float(v["epsilon"]) / KCAL_IN_KJ)
               for t, v in lj.items()},
    }


def samples_from_scans(scans, molecules) -> list[dict]:
    """Fit samples from dimer-scan dicts (dimers.read_scan) and per-molecule data.

    molecules maps the molecule name to {"elements", "types", "charges"}; the atom order of
    the scan geometries must match (elements compared, no silent reordering). Rows with null
    energies (a --geometry-only scan) are refused.
    """
    samples = []
    for scan in scans:
        fam = scan.get("family") or f"{scan['name_a']}-{scan['name_b']}"
        for side, name in (("a", scan["name_a"]), ("b", scan["name_b"])):
            if name not in molecules:
                raise ValueError(f"{fam}: no molecule data (--toml/--resp) for {name!r}")
            if molecules[name]["elements"] != scan[f"elements_{side}"]:
                raise ValueError(
                    f"{fam}: atom order of {name!r} differs between the scan and the "
                    f"charge/type source (no silent reordering)"
                )
        ma, mb = molecules[scan["name_a"]], molecules[scan["name_b"]]
        for g in scan["geometries"]:
            if g["e_int_kcalmol"] is None:
                raise ValueError(f"{fam}: a geometry has no energy (a --geometry-only scan?)")
            samples.append(
                {
                    "family": fam,
                    "xyz_a": [[x, y, z] for _, x, y, z in g["xyz_a"]],
                    "xyz_b": [[x, y, z] for _, x, y, z in g["xyz_b"]],
                    "types_a": ma["types"],
                    "types_b": mb["types"],
                    "q_a": ma["charges"],
                    "q_b": mb["charges"],
                    "e_qm_kcal": float(g["e_int_kcalmol"]),
                }
            )
    if not samples:
        raise ValueError("no fit samples: the scans are empty")
    return samples


def _pair_sums(xyz_a, xyz_b, types_a, types_b) -> dict:
    """Per unordered type pair: sum r^-12 and sum r^-6 over the A--B atom pairs, Å^-12/Å^-6."""
    xa = np.asarray(xyz_a, dtype=float)
    xb = np.asarray(xyz_b, dtype=float)
    r = np.linalg.norm(xa[:, None, :] - xb[None, :, :], axis=2)
    if float(r.min()) < 1e-8:
        raise ValueError("two atoms of the dimer sit on each other")
    r6 = r ** -6
    r12 = r6 * r6
    out: dict[tuple[str, str], list[float]] = {}
    for i, ti in enumerate(types_a):
        for j, tj in enumerate(types_b):
            key = (ti, tj) if ti <= tj else (tj, ti)
            acc = out.setdefault(key, [0.0, 0.0])
            acc[0] += float(r12[i, j])
            acc[1] += float(r6[i, j])
    return out


def fit_lj(samples, *, initial, fixed_types=None, kt_weight_kcal=DEFAULT_KT_WEIGHT_KCAL,
           max_nfev=10000) -> dict:
    """Weighted nonlinear least-squares fit of per-type (sigma, epsilon) to E_QM - E_Coul.

    samples: rows of samples_from_scans. initial: type -> (sigma_ang, epsilon_kcal) start
    values for every free type. fixed_types: type -> (sigma, epsilon) held fixed. Fitted in
    the log (positivity), solved with scipy.optimize.least_squares (MINPACK lm). Returns the
    parameters with Jacobian/delta-method uncertainties, RMSE per family and the settings.
    """
    from scipy.optimize import least_squares

    fixed_types = {str(t): (float(s), float(e)) for t, (s, e) in (fixed_types or {}).items()}
    initial = {str(t): (float(s), float(e)) for t, (s, e) in initial.items()}
    for t, (s, e) in {**initial, **fixed_types}.items():
        if s <= 0 or e <= 0:
            raise ValueError(f"type {t!r}: sigma and epsilon must be positive, got {(s, e)}")
    types = sorted({t for s in samples for t in (*s["types_a"], *s["types_b"])})
    unknown = [t for t in types if t not in initial and t not in fixed_types]
    if unknown:
        raise ValueError(f"no start values for the free types {unknown} (--toml [lj] tables)")
    free = [t for t in types if t not in fixed_types]
    prep = []
    for s in samples:
        e_coul = coulomb_energy_kcal(s["xyz_a"], s["xyz_b"], s["q_a"], s["q_b"])
        prep.append(
            {
                "family": s["family"],
                "pairs": _pair_sums(s["xyz_a"], s["xyz_b"], s["types_a"], s["types_b"]),
                "target": float(s["e_qm_kcal"]) - e_coul,
                "e_qm": float(s["e_qm_kcal"]),
            }
        )
    w = repulsion_weights([p["e_qm"] for p in prep], kt_weight_kcal)
    sqrtw = np.sqrt(w)

    def unpack(x) -> dict:
        p = dict(fixed_types)
        for k, t in enumerate(free):
            p[t] = (math.exp(x[2 * k]), math.exp(x[2 * k + 1]))
        return p

    def model(p, s) -> float:
        e = 0.0
        for (ti, tj), (r12, r6) in s["pairs"].items():
            sig = math.sqrt(p[ti][0] * p[tj][0])
            eps = math.sqrt(p[ti][1] * p[tj][1])
            sig6 = sig ** 6
            e += 4.0 * eps * (sig6 * sig6 * r12 - sig6 * r6)
        return e

    def residual(x) -> np.ndarray:
        p = unpack(x)
        return sqrtw * np.array([model(p, s) - s["target"] for s in prep])

    x0 = np.array([[math.log(initial[t][0]), math.log(initial[t][1])] for t in free]).ravel()
    m, npar = len(prep), len(x0)
    dof = m - npar
    if dof < 1:
        raise ValueError(f"underdetermined: {m} samples for {npar} free parameters")
    t0 = time.time()
    res = least_squares(residual, x0, method="lm", max_nfev=max_nfev,
                        xtol=1e-14, ftol=1e-14, gtol=1e-14)
    s2 = 2.0 * res.cost / dof
    std = np.sqrt(np.diag(s2 * np.linalg.inv(res.jac.T @ res.jac)))
    p_fit = unpack(res.x)
    resid = np.array([model(p_fit, s) - s["target"] for s in prep])
    fams = sorted({s["family"] for s in prep})
    parameters = {}
    for t in types:
        sig, eps = p_fit[t]
        row = {
            "sigma_ang": sig,
            "epsilon_kcal_mol": eps,
            "sigma_nm": sig / 10.0,
            "epsilon_kj_mol": eps * KCAL_IN_KJ,
            "fixed": t in fixed_types,
        }
        if t in fixed_types:
            row["sigma_err_ang"] = 0.0
            row["epsilon_err_kcal_mol"] = 0.0
        else:
            k = free.index(t)
            row["sigma_err_ang"] = sig * std[2 * k]
            row["epsilon_err_kcal_mol"] = eps * std[2 * k + 1]
        parameters[t] = row
    return {
        "format": FORMAT,
        "format_version": FORMAT_VERSION,
        "units": {"sigma": "angstrom", "epsilon": "kcal/mol", "energy": "kcal/mol"},
        "mixing": "geometric (OPLS): sigma_ij = sqrt(s_i s_j), epsilon_ij = sqrt(e_i e_j)",
        "coulomb_constant": "k_e e^2 N_A = 332.0637 kcal mol^-1 Å^-1 e^-2 (CODATA 2018)",
        "weights": "w = min(1, exp(-E_QM/kT_w)) [mine, to be decided]",
        "kt_weight_kcal_mol": float(kt_weight_kcal),
        "parameters": parameters,
        "rmse_kcal_mol": float(np.sqrt(np.mean(resid**2))),
        "rmse_by_family_kcal_mol": {
            f: float(np.sqrt(np.mean([r**2 for r, s in zip(resid, prep, strict=True)
                                      if s["family"] == f])))
            for f in fams
        },
        "n_samples": m,
        "n_free_params": npar,
        "n_fixed_types": len(fixed_types),
        "solver": {
            "method": "scipy.optimize.least_squares(method='lm'), parameters in the log",
            "success": bool(res.success),
            "optimality": float(res.optimality),
            "nfev": int(res.nfev),
            "wall_s": round(time.time() - t0, 3),
        },
    }


def _name_path(values, what) -> dict:
    out = {}
    for v in values or []:
        if "=" not in v:
            raise ValueError(f"--{what} expects NAME=PATH, got {v!r}")
        name, _, p = v.partition("=")
        out[name] = Path(p)
    return out


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--scan", action="append", required=True,
                    help="dimer-scan JSON of dimers.py (repeatable)")
    ap.add_argument("--toml", action="append",
                    help="NAME=PATH builder molecule TOML: atom types, charges, [lj] start "
                    "values (repeatable; required for every molecule of the scans)")
    ap.add_argument("--resp", action="append",
                    help="NAME=PATH resp.py charge JSON: overrides the TOML charges "
                    "(repeatable)")
    ap.add_argument("--fixed", action="append",
                    help="TYPE=SIGMA_ANG,EPS_KCAL held fixed (repeatable)")
    ap.add_argument("--kt-weight", type=float, default=DEFAULT_KT_WEIGHT_KCAL,
                    help="kT_w of the repulsive-point down-weighting, kcal/mol [mine]")
    ap.add_argument("--max-nfev", type=int, default=10000)
    ap.add_argument("--out", type=Path, required=True, help="fit JSON, e.g. lj_fit.json")
    args = ap.parse_args()
    sys_path_fix()  # dimers.py sits next to this file, not on sys.path
    import dimers

    tomls = _name_path(args.toml, "toml")
    resps = _name_path(args.resp, "resp")
    molecules = {}
    for name in sorted(set(tomls) | set(resps)):
        if name not in tomls:
            raise ValueError(f"{name!r}: atom types come from the builder TOML; --toml missing")
        ff = read_builder_ff(tomls[name])
        mol = {"elements": ff["elements"], "types": ff["types"], "charges": ff["charges"]}
        if name in resps:
            resp = read_resp_charges(resps[name])
            if resp["elements"] != ff["elements"]:
                raise ValueError(
                    f"{name!r}: atom order differs between {resps[name]} and {tomls[name]} "
                    "(no silent reordering)"
                )
            mol["charges"] = resp["charges"]
        molecules[name] = mol
    scans = [dimers.read_scan(p) for p in args.scan]
    samples = samples_from_scans(scans, molecules)
    initial: dict = {}
    for name, p in tomls.items():
        initial.update(read_builder_ff(p)["lj"])
    fixed = {}
    for v in args.fixed or []:
        t, _, vals = v.partition("=")
        s, _, e = vals.partition(",")
        fixed[t] = (float(s), float(e))
    result = fit_lj(samples, initial=initial, fixed_types=fixed,
                    kt_weight_kcal=args.kt_weight, max_nfev=args.max_nfev)
    result["inputs"] = {
        "scans": [str(p) for p in args.scan],
        "tomls": {k: str(v) for k, v in tomls.items()},
        "resp": {k: str(v) for k, v in resps.items()},
        "sha256": {
            str(p): hashlib.sha256(Path(p).read_bytes()).hexdigest()
            for p in [*args.scan, *tomls.values(), *resps.values()]
        },
    }
    args.out.write_text(json.dumps(result, indent=1) + "\n", encoding="utf-8")
    print(f"{args.out}: RMSE {result['rmse_kcal_mol']:.4f} kcal/mol over "
          f"{result['n_samples']} points, {result['n_free_params']} free parameters")


def sys_path_fix() -> None:
    """Allow `python lj_fit.py` from any cwd: dimers.py is imported as a sibling file."""
    import sys

    here = str(Path(__file__).resolve().parent)
    if here not in sys.path:
        sys.path.insert(0, here)


if __name__ == "__main__":
    main()
