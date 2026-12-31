"""R1's Li+ pair fit: the rule of POL-R1 §3.4, L7, the sensitivity to q' and the diagnosis (README.md).

    PY=tools/oracle/.venv/bin/python          # run.sh calls all of this
    $PY studies/2026-12-31_r1-li-fit/r1_li.py printed-params   # local/printed_params.json: SI Table 7 charges, the rest R1's
    $PY studies/2026-12-31_r1-li-fit/r1_li.py report           # result/r1_li_fit.json and the tables of the README

The fits themselves are tools/abinitio/fit_li_pairs.py's. The held-out points of L5 and L6 (r1_li_offaxis_*.json; the PF6- edge and
vertex minima) are not evaluated with any variant, and there is no code for it here: they stay unseen for the final charges.
"""

from __future__ import annotations

import argparse
import copy
import dataclasses
import hashlib
import json
import sys
from collections.abc import Callable, Sequence
from decimal import Decimal
from pathlib import Path

import numpy as np
from scipy.interpolate import CubicSpline

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
LOCAL = HERE / "local"
QM = REPO / "tools" / "qm" / "results"
for sub in ("abinitio", "oracle", "ffcheck", "qm"):
    sys.path.insert(0, str(REPO / "tools" / sub))
sys.path.insert(0, str(HERE))
import fit_li_pairs as f
import fixed_structure as fs
import li_binding_drude as lbd
import oracle
import tail_qm

KCAL = f.KCAL_IN_KJ
NM = f.NM_PER_ANGSTROM
CARBONATES = ("EC", "EMC", "DMC", "VC")
SHARED = ("EC", "EMC", "DMC")  # POL-R1 §3.4, variant S
STATUS = ("candidate, for the author's review; provisional: made with q' that may change (#197); not a parameter, never into a "
          "template, a package or ucmd-builder")  # fmt: skip
HELD_OUT = "not evaluated: no variant selected, and the points stay unseen until R1's q' are final (#197)"
B_SCAN_PER_ANGSTROM = np.round(np.arange(1.5, 8.0001, 0.05), 2)  # diagnosis only: decay of the exponential wall


# --- the rule (README §2) -------------------------------------------------------------------------------------------


def misses(case: dict) -> list[str]:
    """Every band of L1-L4 that a variant misses, over all its curves (held-out VC included), by the letter."""
    out = [f"{band} {sp}" for band in ("L1", "L2", "L3") for sp, ev in case["curves"].items() if not ev[band]]
    return out + [f"L4 {d['pair']}" for d in case["L4"] if d["pass"] is False]


def select(s: dict, p: dict) -> str | None:
    """§3.4: S if it meets every band, else P if it does (§3.5: "if S and P both miss"), else none."""
    if not misses(s):
        return "S"
    return None if misses(p) else "P"


# --- parameters ----------------------------------------------------------------------------------------------------


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def params_record(path: Path) -> dict:
    """File hash, a hash of the numbers the fit reads (it does not change with date and commit), exact charge sums."""
    doc = json.loads(path.read_text(encoding="utf-8"), parse_float=Decimal)
    used, sums = {}, {}
    for sp, entry in sorted(doc["species"].items()):
        used[sp] = [[a["name"], str(round(Decimal(a["q_e"]), 6)), str(round(Decimal(a["alpha_lumped_A3"]), 6))]
                    for a in entry["atoms"]]  # fmt: skip
        total = sum(Decimal(a["q_e"]) for a in entry["atoms"])
        sums[sp] = {"sum_e": str(total), "formal_e": int(entry["charge"]), "exact": total == int(entry["charge"])}
    canon = json.dumps(used, sort_keys=True, separators=(",", ":"))
    return {"sha256": sha256(path), "sha256_of_q_and_alpha": hashlib.sha256(canon.encode()).hexdigest(),
            "generated": doc["generated"], "charge_sums": sums}  # fmt: skip


def printed_params(params: dict, solvents: dict) -> dict:
    """R1's file with OPLS&Pol's printed q' (SI Table 7) for EC, EMC, DMC and CL&P's for PF6-; every α stays R1's.
    VC has no printed charges and is left out."""
    table = lbd.load_parameters()
    out = copy.deepcopy(params)
    del out["species"]["VC"]
    for sp in SHARED:
        mt = solvents["molecule_types"][sp]
        el = [a["element"] for a in mt["atoms"]]
        labels = lbd.label_atoms(sp, el, [tuple(b["atoms"]) for b in mt["bonds"]])
        q = {a["label"]: a["q"] for a in table["molecules"][sp]["atoms"]}
        for a, t, lab in zip(out["species"][sp]["atoms"], mt["atoms"], labels, strict=True):
            assert a["name"] == t["name"]
            a["q_e"] = q[lab]
    clp = {a["label"]: a["q"] for a in table["ions"]["PF6-"]["atoms"]}
    for a in out["species"]["PF6"]["atoms"]:
        a["q_e"] = clp["P" if a["element"] == "P" else "FP"]
    out["stage"] = "sensitivity only: R1 with the printed q'"
    return out


# --- models ------------------------------------------------------------------------------------------------------------


def package_of(sp: str) -> Path:
    return LOCAL / "packages" / ("m0_EC.ucsys" if sp.startswith("PF6") else f"m0_{sp}.ucsys")


def model(sp: str, params: dict, **kw) -> f.DrudeModel:
    curve = f.load_curve(QM / f"r1_li_scan_{sp}.json")
    return f.DrudeModel(package_of(sp), curve, params, li_lj=lbd.paper_lj_li(), **kw)


def merged_document(a: dict, b: dict) -> dict:
    """One spec-0.2 document with the molecule types of both packages (solvents, and Li+ with PF6-). The K_LJ rows
    Li+-solvent are 1, as R1 defines for every Li+ pair; solvent-PF6- has none (no r_CoM yet) and never occurs here."""
    out = copy.deepcopy(a)
    out["molecule_types"] |= copy.deepcopy(b["molecule_types"])
    ff, other = out["forcefield"], b["forcefield"]
    ff["atom_types"] |= copy.deepcopy(other["atom_types"])
    ff["drude"] = copy.deepcopy(other["drude"])  # carries Li+'s Tang-Toennies damping
    ff["lj_species_scale"] += copy.deepcopy(other["lj_species_scale"])
    ff["lj_species_scale"] += [{"molecule_types": ["Li", sp], "epsilon_scale": 1.0} for sp in a["molecule_types"]]
    return out


def topology(doc: dict, counts: Sequence[tuple[str, int]]) -> oracle.Topology:
    """Li+ and solvents in the gas phase from the merged document."""
    n = sum(len(doc["molecule_types"][k]["atoms"]) * m for k, m in counts)
    one = {**doc, "components": [{"molecule_type": k, "count": m} for k, m in counts], "cell_nm": None,
           "atom_count": n, "periodicity": [False, False, False]}  # fmt: skip
    return oracle.topology_from_document(one, np.zeros((n, 3)))


def coefficients(case: dict, sp: str) -> list[float]:
    fit = case["fit"] if case["variant"] == "S" else case["curves"][sp]["fit"]
    return list(fit["coefficients"].values())


def fitted_force(models: dict, solvents: Sequence[str], coefs: dict):
    """The fitted Li+-O(carbonyl) term minus the package's own, for Li+ (atom 0) and the solvents after it."""
    atoms, terms, off = [], [], 1
    for sp in solvents:
        t = f.template_pair_terms(models[sp], "12-6", coefs[sp], 1.0)
        atoms += range(off, off + len(t))
        terms.append(t)
        off += len(t)
    return f.pair_force(0, atoms, np.vstack(terms))


def carbonyl(models: dict, solvents: Sequence[str]) -> list[int]:
    out, off = [], 1
    for sp in solvents:
        m = models[sp]
        out.append(off + m.template_to_qm.index(int(m.pair_atoms[0])))
        off += len(m.template_to_qm)
    return out


def template_positions(doc: dict, sp: str, el: list[str], xyz_nm: np.ndarray) -> np.ndarray:
    mt = doc["molecule_types"][sp]
    maps = f.geometry_mappings([a["element"] for a in mt["atoms"]], [b["atoms"] for b in mt["bonds"]], el, xyz_nm)
    if not maps:
        raise ValueError(f"{sp}: the QM geometry does not match the template")
    return xyz_nm[np.array(maps[0])]


def bound(doc: dict, models: dict, solvents: list[str], x_li: np.ndarray, x_s: list[np.ndarray],
          x_free: list[np.ndarray], coefs: dict) -> dict:  # fmt: skip
    """Relaxed E_bind (kcal/mol), relaxed Li-O (Å) and the rigid E_int at the given complex geometry. Li+ alone has E = 0."""
    counts = [("Li", 1)] + [(sp, 1) for sp in solvents]
    top = topology(doc, counts)
    x = np.vstack([x_li[None], *x_s])
    r = fs.gas_phase(top, x, minimize=True, extra_forces=[fitted_force(models, solvents, coefs)])

    def total(rec):
        return rec["E"] + rec["permanent"]["extra"]

    alone_min = alone_rigid = 0.0
    for sp, xs, xf in zip(solvents, x_s, x_free, strict=True):
        one = fs.single_molecule(doc, sp)
        alone_rigid += fs.gas_phase(one, xs)["single_point"]["E"]
        alone_min += fs.gas_phase(one, xf, minimize=True)["minimized"]["E"]
    xm = np.array(r["minimized"]["positions_nm"])
    li_o = [float(np.linalg.norm(xm[o] - xm[0]) / NM) for o in carbonyl(models, solvents)]
    return {"e_bind_kcalmol": round((total(r["minimized"]) - alone_min) / KCAL, 3),
            "li_o_angstrom": [round(v, 4) for v in li_o],
            "e_int_rigid_kcalmol": round((total(r["single_point"]) - alone_rigid) / KCAL, 3)}  # fmt: skip


# --- L7 (no band) --------------------------------------------------------------------------------------------------


def l7(doc: dict, models: dict, cases: dict[str, dict]) -> dict:
    dimers = {}
    refs = json.loads((QM / "li_binding_mp2_aug-cc-pvtz.json").read_text())
    refs += [r for r in json.loads((QM / "r1_li_minima_mp2_aug-cc-pvtz.json").read_text()) if "VC" in r["start"]]
    for ref in refs:
        rows = [ln.split() for ln in ref["complex_xyz"].splitlines() if len(ln.split()) == 4]
        el = [a[0].capitalize() for a in rows]
        xyz = np.array([a[1:] for a in rows], float) * NM
        sp = next((s for s in ("EMC", "DMC", "EC", "VC") if f"_{s}_" in f"_{ref['start']}"), None)
        if sp is None:  # PC: not in the target, no R1 parameters
            continue
        i = el.index("Li")
        rest = [k for k in range(len(el)) if k != i]
        xs = template_positions(doc, sp, [el[k] for k in rest], xyz[rest])
        row = {"qm_e_bind_mp2_atz_kcalmol": ref["e_bind_kcalmol"],
               "qm_li_o_angstrom": round(float(np.linalg.norm(xyz[rest] - xyz[i], axis=1).min() / NM), 4)}  # fmt: skip
        for v, case in cases.items():
            row[v] = bound(doc, models, [sp], xyz[i], [xs], [xs], {sp: coefficients(case, sp)})
        dimers[sp] = row
    clusters = []
    for c in sorted(
        json.loads((QM / "t6_clusters_wb97m-v_sp.json").read_text()), key=lambda c: c["solvents"].count("EC")
    ):
        el = [a[0] for a in c["complex_xyz"]]
        xyz = np.array([a[1:] for a in c["complex_xyz"]], float) * NM
        assert el[0] == "Li"
        xs, xf, k = [], [], 1
        for sp, alone in zip(c["solvents"], c["solvent_alone"], strict=True):
            n = len(doc["molecule_types"][sp]["atoms"])
            xs.append(template_positions(doc, sp, el[k : k + n], xyz[k : k + n]))
            a_el = [a[0] for a in alone["xyz_alone"]]
            xf.append(template_positions(doc, sp, a_el, np.array([a[1:] for a in alone["xyz_alone"]], float) * NM))
            k += n
        qm = f.qm_cluster_numbers(c)
        row = {"n_ec": c["solvents"].count("EC"), "qm_e_bind_nocp_kcalmol": qm["e_bind_kcalmol"],
               "qm_mean_li_o_angstrom": round(float(np.mean(qm["li_o_angstrom"])), 4),
               "qm_e_int_rigid_nocp_kcalmol": qm.get("e_int_nocp_kcalmol")}  # fmt: skip
        for v, case in cases.items():
            r = bound(
                doc, models, c["solvents"], xyz[0], xs, xf, {s: coefficients(case, s) for s in set(c["solvents"])}
            )
            r["mean_li_o_angstrom"] = round(float(np.mean(r["li_o_angstrom"])), 4)
            row[v] = r
        clusters.append(row)
    return {"band": None, "dimers": dimers, "clusters": clusters,
            "caveats": "clusters: ωB97M-V/def2-TZVPD on ωB97X-D/def2-SVP geometries, no counterpoise; n = 4 is probably not a "
                       "minimum (T6, stage 1b)"}  # fmt: skip


# --- diagnosis (README §6; written after the miss) -------------------------------------------------------------------


def point_charges(m: f.DrudeModel) -> np.ndarray:
    """Energy (kcal/mol) of +1 e in the Coulomb field of q' alone, at the Li+ positions of the curve."""
    r = np.linalg.norm(m.curve.li_nm[:, None] - m.curve.partner_nm[None], axis=2)
    return f.COULOMB_KJMOL_NM * (m.q_prime[None] / r).sum(axis=1) / KCAL


def self_dipole_term(m: f.DrudeModel, bare: f.DrudeModel) -> np.ndarray:
    """Energy (kcal/mol) of Li+ with the dipoles that the partner's own q' induce in it: the change of E_int when they are
    frozen out. Li+'s own polarization and the Tang-Toennies damping are in both, so they cancel to second order."""
    return (m.e_rest(m.curve.li_nm, 1.0) - bare.e_rest(m.curve.li_nm, 1.0)) / KCAL


def decompose(sp: str, params: dict, m: f.DrudeModel, bare: f.DrudeModel, tail: dict) -> dict:
    """E_rest of R1 split along the curve (kcal/mol), and the QM's own potential at the Li+ positions, for the partner in its
    complex geometry and in the free one that q' were fitted at (tail_qm.py)."""
    c = m.curve
    perm, own = point_charges(m), self_dipole_term(m, bare)
    lj = m.e_lj_rest(c.li_nm) / KCAL
    rest = m.e_rest(c.li_nm, 1.0) / KCAL
    steps = tail["steps"]
    minima = json.loads((QM / f"r1_minima_{tail_qm.SPECIES[sp]}.json").read_text())
    rmsd, conformer, z = tail_qm.free_partner(minima, c.elements, c.partner_nm / NM)
    if abs(rmsd - steps[f"{sp}.esp_free"]["heavy_rmsd_angstrom"]) > 1e-6:
        raise SystemExit(f"{sp}: the free geometry is not the one of tail_qm.json")
    free = dataclasses.replace(c, partner_nm=z * NM)
    m0, bare0 = (
        f.DrudeModel(package_of(sp), free, params, li_lj=lbd.paper_lj_li(), self_polarization=x) for x in (True, False)
    )
    qm_c, qm_f = (np.array(steps[f"{sp}.{k}"]["e_point_charge_kcalmol"]) for k in ("esp_complex", "esp_free"))
    out = {
        "offsets_angstrom": c.offsets_angstrom, "e_qm": c.e_qm_kcalmol, "q_alone": perm, "self_dipoles": own,
        "response_to_li": rest - own - lj - perm, "lj_other_pairs": lj, "left_for_the_pair_term": c.e_qm_kcalmol - rest,
        "qm_potential_complex_geometry": qm_c, "qm_potential_free_geometry": qm_f,
        "q_alone_free_geometry": point_charges(m0), "self_dipoles_free_geometry": self_dipole_term(m0, bare0),
    }  # fmt: skip
    out = {k: [round(float(x), 3) for x in v] for k, v in out.items()}
    ind = steps[f"{sp}.induction"]
    return out | {"free_conformer": conformer, "qm_response_at_plus_2": ind["induction_kcalmol"],
                  "qm_potential_plus_response_at_plus_2": ind["total_kcalmol"]}  # fmt: skip


def tail_budget(d: dict) -> dict:
    """What the model lacks at the outermost point (kcal/mol, negative: QM binds more), part by part. The parts are QM minus model
    from tail_qm.py; `rest` is what they leave: exchange, dispersion, the other LJ pairs and the difference between B3LYP and cbs-cv."""
    k = -1
    qm_shift = d["qm_potential_complex_geometry"][k] - d["qm_potential_free_geometry"][k]
    model_shift = d["q_alone"][k] - d["q_alone_free_geometry"][k]
    out = {
        "missing": d["left_for_the_pair_term"][k],
        "self_dipoles": -d["self_dipoles"][k],
        "geometry_response": qm_shift - model_shift,
        "fit_of_q": d["qm_potential_free_geometry"][k] - d["q_alone_free_geometry"][k],
        "response_to_li": d["qm_response_at_plus_2"] - d["response_to_li"][k],
    }  # fmt: skip
    out["rest"] = out["missing"] - sum(v for n, v in out.items() if n != "missing")
    return {n: round(v, 2) for n, v in out.items()}


def qm_minimum(curve: f.Curve) -> float:
    """Where the QM curve itself has its minimum (cubic spline through its points), relative to offset 0, the MP2/aTZ minimum."""
    spline = CubicSpline(curve.r_angstrom, curve.e_qm_kcalmol)
    r0 = float(curve.r_angstrom[curve.i0])
    r, _ = f.line_minimum(spline, r0 - 0.2, r0 + 0.2)
    return round(r - r0, 4)


def wall_fit(curve: f.Curve, e_rest: Callable[[np.ndarray], np.ndarray], form: str) -> dict:
    """Diagnosis: the design's objective with E_rest (kcal/mol, of r in Å) replaced, for 12-6 or A exp(-B r) - C/r^6 (A, C ≥ 0, B
    scanned). The exponential is no proposal of parameters: it shows what the r^-12 wall costs."""
    r, b = curve.r_angstrom, f.Bands().weight(curve.e_qm_kcalmol)
    y = (curve.e_qm_kcalmol - e_rest(r)) / b
    best = None
    for decay in [None] if form == "12-6" else B_SCAN_PER_ANGSTROM:

        def columns(x, decay=decay):
            return np.column_stack([x**-12.0 if decay is None else np.exp(-decay * x), -(x**-6.0)])

        a = columns(r) / b[:, None]
        s = np.linalg.norm(a, axis=0)
        coef = f.nnls(a / s, y) / s
        z = a @ coef - y
        if best is None or z @ z < best[0]:
            best = (float(z @ z), decay, z, coef, columns)
    _, decay, z, coef, columns = best
    r_min, _ = f.line_minimum(lambda x: e_rest(x) + columns(x) @ coef, float(r.min()), float(r.max()), step=0.02)
    off = None if r_min is None else round(r_min - float(r[curve.i0]), 4)
    return {"form": form, "weighted_rms": round(float(np.sqrt(np.mean(z * z))), 2),
            "max_abs_z": round(float(np.abs(z).max()), 2), "ff_min_offset_angstrom": off,
            "L1": bool(abs(z[curve.i0]) <= 1), "L2": bool(np.sqrt(np.mean(z * z)) <= 1 and np.abs(z).max() <= 2),
            "L3": off is not None and abs(off) <= f.Bands().l3_angstrom, "z": [round(float(x), 2) for x in z],
            **({} if decay is None else {"decay_per_angstrom": float(decay),
                                         "decay_at_scan_edge": bool(decay in B_SCAN_PER_ANGSTROM[[0, -1]])})}  # fmt: skip


def diagnosis(params: dict, models: dict, tail: dict) -> dict:
    out: dict = {"decomposition": {}, "wall_fits": {}}
    bare = {sp: model(sp, params, self_polarization=False) for sp in models}
    for sp, m in models.items():
        c, d = m.curve, decompose(sp, params, m, bare[sp], tail)
        out["decomposition"][sp] = d | {
            "tail_budget_at_plus_2": tail_budget(d),
            "qm_curve_minimum_offset_angstrom": qm_minimum(c),
        }
        if (
            sp in CARBONATES
        ):  # one Li-O contact; the PF6- face has three Li-F, for which wall_fit's single r does not hold
            shift = CubicSpline(c.r_angstrom, np.subtract(d["qm_potential_complex_geometry"], d["q_alone"]))

            def rest(x, mdl):
                return mdl.e_rest(mdl.curve.li_at(x), 1.0) / KCAL

            levels = {"R1": lambda x, a=m: rest(x, a), "self-dipoles frozen out": lambda x, a=bare[sp]: rest(x, a),
                      "and QM potential instead of q'": lambda x, a=bare[sp], s=shift: rest(x, a) + s(x)}  # fmt: skip
            out["wall_fits"][sp] = {k: [wall_fit(c, e, form) for form in ("12-6", "exp-6")] for k, e in levels.items()}
    solvents = {sp: bare[sp] for sp in CARBONATES}
    out["fits_with_self_dipoles_frozen_out"] = {
        v: case_record(f.fit_case(solvents, "12-6", "i", 1.0, v, SHARED, f.Bands())) for v in "SP"}  # fmt: skip
    sapt = {}
    for x in json.loads((QM / "ai1_li.json").read_text()):
        sp, lv = x["name"].split()[1], x["levels"]["sapt2+(3)dmp2"]
        sapt[sp] = {k: round(lv[f"{k}_kcalmol"], 2) for k in ("elst", "exch", "ind", "disp", "e_int")}
    out["sapt2+(3)dmp2_atz_at_the_minimum"] = sapt
    return out


# --- report -------------------------------------------------------------------------------------------------------------


def case_record(case: dict) -> dict:
    def pair(fit):
        if fit["degenerate"]:
            return {"degenerate": fit["degenerate"], "coefficients": fit["coefficients"], "chi2": round(fit["chi2"], 2),
                    "dof": fit["dof"]}  # fmt: skip
        return {"sigma_angstrom": round(fit["sigma_nm"] / NM, 4), "sigma_se_angstrom": round(fit["sigma_se_nm"] / NM, 4),
                "epsilon_kjmol": round(fit["epsilon_kjmol"], 3), "epsilon_se_kjmol": round(fit["epsilon_se_kjmol"], 3),
                "chi2": round(fit["chi2"], 2), "dof": fit["dof"]}  # fmt: skip

    curves = {}
    for sp, ev in case["curves"].items():
        curves[sp] = {k: v for k, v in ev.items() if k != "fit"} | ({"pair": pair(ev["fit"])} if "fit" in ev else {})
    return {"variant": case["variant"], **({"pair": pair(case["fit"])} if "fit" in case else {}), "curves": curves,
            "L4": case["L4"], "misses": misses(case)}  # fmt: skip


def cases_of(name: str) -> dict[str, dict]:
    return {c["variant"]: c for c in json.loads((LOCAL / f"{name}.json").read_text())["cases"]}


def e_rest_two_ways(doc: dict, models: dict) -> float:
    """Largest |E_int| difference (kcal/mol) between the fitter's Drude model and the qm-pol package read by tools/oracle
    (spec 0.2, its own SCF), R1's Li+ LJ as built, over every point of the carbonate curves."""
    worst = 0.0
    for sp in CARBONATES:
        m = models[sp]
        c = m.curve
        x = c.partner_nm[np.array(m.template_to_qm)]
        pair = fs.Evaluator.make(topology(doc, [("Li", 1), (sp, 1)]))
        alone = fs.Evaluator.make(fs.single_molecule(doc, sp)).evaluate(x, scf_tolerance=1e-3)["scf"]["total"]
        r = np.linalg.norm(c.li_nm - c.partner_nm[m.pair_atoms[0]], axis=1)
        s, e = m.sigma[m.pair_atoms[0]], m.epsilon[m.pair_atoms[0]]
        own = 4 * e * ((s / r) ** 12 - (s / r) ** 6)
        for li, a, b in zip(c.li_nm, m.e_rest(c.li_nm, 1.0), own, strict=True):
            t = pair.evaluate(np.vstack([li[None], x]), scf_tolerance=1e-3)["scf"]["total"] - alone
            worst = max(worst, abs(t - (a + b)) / KCAL)
    return worst


def cmd_report() -> int:
    params = json.loads((LOCAL / "r1_params.json").read_text())
    rec = params_record(LOCAL / "r1_params.json")
    if not all(s["exact"] for s in rec["charge_sums"].values()):
        raise SystemExit(f"a charge sum is not exact: {rec['charge_sums']}")
    main_fit, check = cases_of("fit_i"), cases_of("fit_ii")
    for v in "SP":  # target ii at q = 1 must be the same fit
        for sp in CARBONATES:
            d = np.abs(
                np.subtract(main_fit[v]["curves"][sp]["residual_kcalmol"], check[v]["curves"][sp]["residual_kcalmol"])
            )
            if d.max() > 1e-3:
                raise SystemExit(f"targets i and ii differ at q = 1: {v} {sp} {d.max()}")
    chosen = select(main_fit["S"], main_fit["P"])
    if chosen is not None:
        raise SystemExit(f"variant {chosen} meets L1-L4: update the README first; L5 and L6 stay unseen (HELD_OUT)")
    pf6 = cases_of("fit_pf6")["P"]
    models = {sp: model(sp, params) for sp in (*CARBONATES, "PF6FACE")}
    doc = merged_document(*(fs.read_document(LOCAL / "packages" / f"{n}.ucsys") for n in ("pol_solvents", "pol_salt")))
    tail = json.loads((HERE / "result" / "tail_qm.json").read_text())
    prov = json.loads((LOCAL / "fit_i.json").read_text())["provenance"]["curves"]
    out = {
        "format": "ucmd-r1-li-fit", "version": 1, "status": STATUS, "task": "POL-D6",
        "design": "docs/design/POL-R1-qm-inputs.md §3.4, §3.5", "git_head": f.git_head(),
        "r1_params": rec,
        "curves": {k: {x: p[x] for x in ("file", "sha256", "r_angstrom", "offsets_angstrom", "e_qm_kcalmol", "heldout_delta")}
                   for k, p in prov.items()},
        "fits": {v: case_record(main_fit[v]) for v in "SP"},
        "li_f_pf6_face": case_record(pf6),
        "selected_variant": chosen,
        "L5": HELD_OUT, "L6": HELD_OUT,
        "L7": l7(doc, models, main_fit),
        "sensitivity_printed_q": {
            "status": "information only; the author decided for R1's q' on 2026-12-31",
            "fits": {v: case_record(c) for v, c in cases_of("fit_printed").items()},
            "li_f_pf6_face_clp": case_record(cases_of("fit_pf6_clp")["P"])},
        "diagnosis": diagnosis(params, models, tail),
        "check_e_int_against_the_qm_pol_package_kcalmol": float(f"{e_rest_two_ways(doc, models):.1e}"),
    }  # fmt: skip
    dest = HERE / "result" / "r1_li_fit.json"
    dest.write_text(json.dumps(out, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")
    print(tables(out))
    print(f"wrote {dest.relative_to(REPO)}")
    return 0


def tables(out: dict) -> str:
    lines = []
    blocks = [("R1 " + v, c) for v, c in out["fits"].items()] + [("R1 Li-F", out["li_f_pf6_face"])]
    blocks += [("printed q' " + v, c) for v, c in out["sensitivity_printed_q"]["fits"].items()]
    blocks += [("no self-dip. " + v, c) for v, c in out["diagnosis"]["fits_with_self_dipoles_frozen_out"].items()]
    blocks += [("CL&P Li-F", out["sensitivity_printed_q"]["li_f_pf6_face_clp"])]
    for name, c in blocks:
        for sp, ev in c["curves"].items():
            p = ev.get("pair") or c["pair"]
            pair = p.get("degenerate") or (f"σ {p['sigma_angstrom']:.3f}({p['sigma_se_angstrom']:.3f}) Å "
                                           f"ε {p['epsilon_kjmol']:.1f}({p['epsilon_se_kjmol']:.1f})")  # fmt: skip
            lines.append(
                f"{name:14s} {sp:8s} {ev['role']:9s} {pair} | L1 {ev['residual_at_min_kcalmol']:+.2f}/{ev['b_at_min_kcalmol']:.2f} "
                f"{'P' if ev['L1'] else 'miss'} | L2 {ev['weighted_rms']:.2f} {ev['max_abs_z']:.2f} {'P' if ev['L2'] else 'miss'} | "
                f"L3 {ev['ff_min_offset_angstrom']} {'P' if ev['L3'] else 'miss'}")  # fmt: skip
        lines.append(f"{name:14s} L4 " + "; ".join(f"{d['pair']} {d['error_kcalmol']} {d['pass']}" for d in c["L4"]))
    for sp, r in out["L7"]["dimers"].items():
        lines.append(f"L7 {sp}: QM {r['qm_e_bind_mp2_atz_kcalmol']} {r['qm_li_o_angstrom']} | S {r['S']} | P {r['P']}")
    for r in out["L7"]["clusters"]:
        lines.append(f"L7 n={r['n_ec']}: QM {r['qm_e_bind_nocp_kcalmol']} rigid {r['qm_e_int_rigid_nocp_kcalmol']} Li-O "
                     f"{r['qm_mean_li_o_angstrom']} | " + " | ".join(
                         f"{v} {r[v]['e_bind_kcalmol']} rigid {r[v]['e_int_rigid_kcalmol']} Li-O {r[v]['mean_li_o_angstrom']}" for v in "SP"))  # fmt: skip
    for sp, d in out["diagnosis"]["decomposition"].items():
        lines.append(f"decomposition {sp}")
        lines += [f"  {k:34s} {v}" for k, v in d.items()]
    for sp, d in out["diagnosis"]["wall_fits"].items():
        for k, rows in d.items():
            lines.append(f"wall {sp:4s} {k:32s} " + " | ".join(
                f"{r['form']} RMS {r['weighted_rms']} max {r['max_abs_z']} L3 {r['ff_min_offset_angstrom']} pass {[k for k in ('L1', 'L2', 'L3') if r[k]]}"
                + (f" B {r['decay_per_angstrom']}{' (edge)' if r['decay_at_scan_edge'] else ''}" if "decay_per_angstrom" in r else "")
                for r in rows))  # fmt: skip
    lines.append(f"SAPT {out['diagnosis']['sapt2+(3)dmp2_atz_at_the_minimum']}")
    lines.append(f"E_int, two codes: {out['check_e_int_against_the_qm_pol_package_kcalmol']} kcal/mol")
    return "\n".join(lines)


def main(argv: Sequence[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("cmd", choices=("printed-params", "report"))
    if ap.parse_args(argv).cmd == "report":
        return cmd_report()
    params = json.loads((LOCAL / "r1_params.json").read_text())
    solvents = fs.read_document(LOCAL / "packages" / "pol_solvents.ucsys")
    (LOCAL / "printed_params.json").write_text(json.dumps(printed_params(params, solvents), indent=1) + "\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
