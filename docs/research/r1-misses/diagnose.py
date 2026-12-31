"""Why R1 misses the reproduction bands of q' and of the atomic polarizabilities: every number of README.md.

    tools/oracle/.venv/bin/python docs/research/r1-misses/diagnose.py [--out docs/research/r1-misses/result.json]

Reads the stored QM (tools/qm/results/r1_minima_*, r1_snapshots_*, r1_free_atoms.json), the printed values of OPLS&Pol
(docs/research/opls-pol/parameters.json) and the small new QM of this note (probe_qm.json). About a minute, one thread.
It sets no parameter and changes no band. "printed" is Wang & Wu 2026, SI Tables 7 and 9; "R1" is ours.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path[:0] = [str(ROOT / "tools/qm"), str(ROOT / "tools/ffcheck")]
import pol_r1_common as c
import pol_r1_params as params
from li_binding_drude import label_atoms

RESULTS = ROOT / "tools/qm/results"
TABLES = json.loads((ROOT / "docs/research/opls-pol/parameters.json").read_text())
SPECIES = ("EC", "DMC", "EMC")
BAND_Q = (0.05, 0.03)  # POL-R1 design §6: max |Δq| and RMS, e
BAND_ALPHA = 0.10  # each lumped heavy atom, relative
THOLE_A = 2.6  # spec §5.4, OPLS&Pol
A3 = c.ANGSTROM3_PER_BOHR3
KCAL_PER_HARTREE = c.KJMOL_PER_HARTREE / 4.184


def minima(sp: str) -> dict:
    return json.loads((RESULTS / f"r1_minima_{sp}.json").read_text())


def snapshots(sp: str) -> list[dict]:
    doc = json.loads((RESULTS / f"r1_snapshots_{sp}.json").read_text())
    return [s["desc"] for s in doc["snapshots"].values()]


def printed(sp: str, m: dict) -> tuple[list[str], np.ndarray, np.ndarray]:
    """Labels, q' (Table 7) and α (Table 9) in our atom order; labels as in SI Fig. 1."""
    labels = label_atoms(sp, m["elements"], [tuple(b) for b in m["bonds"]])
    t = {a["label"]: a for a in TABLES["molecules"][sp]["atoms"]}
    return labels, np.array([t[x]["q"] for x in labels]), np.array([t[x]["alpha"] for x in labels])


def deviation(q, ref) -> list[float]:
    d = np.asarray(q) - np.asarray(ref)
    return [float(np.abs(d).max()), float(np.sqrt((d**2).mean()))]


def in_band(dev) -> bool:
    return dev[0] <= BAND_Q[0] and dev[1] <= BAND_Q[1]


def dipole(x, q) -> float:
    return float(
        np.linalg.norm(np.asarray(q) @ np.asarray(x)) / c.BOHR_ANGSTROM * c.DEBYE_PER_EBOHR
    )


# --- charges -----------------------------------------------------------------------------------------------------
def esp_data(m: dict, names, radii: str) -> tuple[list, list, list, list]:
    xs, ps, vs, shell = [], [], [], []
    for n in names:
        e = m["conformers"][n]["esp"]
        s = e["sets"][radii]
        x, p = np.array(e["xyz_angstrom"]), np.array(s["points_angstrom"])
        xs.append(x)
        ps.append(p)
        vs.append(np.array(s["esp_au"]))
        d = np.linalg.norm(p[:, None] - x[None], axis=2) / np.array(s["radii_angstrom"])
        shell.append(d.min(axis=1).round(1))
    return xs, ps, vs, shell


def fit(
    m: dict, xs, ps, vs, scale: float = 1.0, stages: int = 2, equivalent: bool = True
) -> np.ndarray:
    """R1's RESP with the restraint multiplied by `scale`; one stage, or no equivalences (averaged afterwards)."""
    el, n = m["elements"], len(m["elements"])
    topo = c.topological_classes(el, m["bonds"])
    if stages == 2:
        keep = c.RESP_A1, c.RESP_A2
        c.RESP_A1, c.RESP_A2 = scale * keep[0], scale * keep[1]
        try:
            return np.array(c.resp_two_stage(el, m["bonds"], xs, ps, vs, 0)["charges"])
        finally:
            c.RESP_A1, c.RESP_A2 = keep
    a = np.array([0.0 if e == "H" else scale * c.RESP_A1 for e in el])
    q = c.resp_stage(xs, ps, vs, 0.0, topo if equivalent else list(range(n)), [True] * n, None, a)
    return np.array([np.mean([q[j] for j in range(n) if topo[j] == topo[i]]) for i in range(n)])


def fit_choices(sp: str, m: dict, ref: np.ndarray) -> dict:
    """Q2–Q5: every fit choice on the stored gas-phase ESP, as [max |Δq|, RMS Δq] against the printed q'."""
    base = params.charge_conformers(sp, m)
    out: dict[str, dict] = {}
    for radii in ("mk", "mantina2009"):
        xs, ps, vs, sh = esp_data(m, base, radii)
        d = {
            f"restraint x {k:g}": deviation(fit(m, xs, ps, vs, k), ref)
            for k in (0, 0.1, 1 / 6, 0.3, 1, 3, 10, 30)
        }
        d["one stage"] = deviation(fit(m, xs, ps, vs, 1, stages=1), ref)
        d["one stage, no restraint"] = deviation(fit(m, xs, ps, vs, 0, stages=1), ref)
        d["no equivalences, averaged"] = deviation(
            fit(m, xs, ps, vs, 0, stages=1, equivalent=False), ref
        )
        for f in c.MK_SHELLS:
            sel = [s == f for s in sh]
            sub = [[a[k] for a, k in zip(z, sel, strict=True)] for z in (ps, vs)]
            for k, tag in ((1, ""), (0, ", no restraint")):
                d[f"shell {f}{tag}"] = deviation(fit(m, xs, *sub, k), ref)
        for n in m["unique"]:
            if [n] != base:
                d[f"conformer {n}"] = deviation(fit(m, *esp_data(m, [n], radii)[:3]), ref)
        if len(m["unique"]) > 1:
            d["all conformers"] = deviation(fit(m, *esp_data(m, m["unique"], radii)[:3]), ref)
        out[radii] = d
    return out


def esp_of(q, x, p, v) -> dict:
    """How well charges q give the ESP v: RMS, and the factor by which v must be scaled to match q's ESP best."""
    (a,) = c._design([x], [p])
    u = a @ np.asarray(q)
    s = float(v @ u / (v @ v))
    return {"rms_au": float(np.sqrt(((u - v) ** 2).mean())), "scale": s,
            "rel_residual_after_scaling": float(np.sqrt(((u - s * v) ** 2).mean() / ((s * v) ** 2).mean()))}  # fmt: skip


def modes(m: dict, x, p, v, ref) -> dict:
    """Q7: eigenvectors of the ESP normal matrix over neutral, symmetric charge changes. For each: the ESP RMS that one
    unit (e, atom-weighted) costs, the part of (printed − our unrestrained fit) along it, and what that part costs."""
    topo = c.topological_classes(m["elements"], m["bonds"])
    n = len(topo)
    t = np.zeros((n, max(topo) + 1))
    t[np.arange(n), topo] = 1
    w = t / np.sqrt(t.sum(axis=0))  # orthonormal in the atoms' metric
    (a,) = c._design([x], [p])
    one = np.ones(n) @ w
    one /= np.linalg.norm(one)
    proj = np.eye(w.shape[1]) - np.outer(one, one)
    ev, vec = np.linalg.eigh(proj @ (w.T @ a.T @ a @ w) @ proj / len(p))
    q0 = fit(m, [x], [p], [v], 0, stages=1)
    base = c.esp_rms(x, p, v, q0)
    rows = []
    for k in range(1, len(ev)):
        dq = float((ref - q0) @ (w @ vec[:, k]))
        cost = np.sqrt(ev[k])
        rows.append({"direction": (w @ vec[:, k]).round(3).tolist(), "esp_rms_per_e": float(cost), "printed_minus_fit_e": dq,
                     "cost_over_fit_rms": float(abs(dq) * cost / base),
                     "range_for_10_percent_rms_e": float(np.sqrt(0.21) * base / cost)})  # fmt: skip
    return {"fit_rms_au": base, "modes": rows}


def medium_rule(ratio: float, mu_printed: float, mu_qm: float) -> str:
    """The rule for "polarized by a medium" (Q8b), as causes.md fixed it before any run in the solvent."""
    if ratio > 2.5:
        return "refuted"
    return "supported" if ratio <= 1.5 and abs(mu_printed / mu_qm - 1) <= 0.05 else "inconclusive"


def charges(probe: dict) -> dict:
    out = {}
    for sp in SPECIES:
        m = minima(sp)
        labels, ref, _ = printed(sp, m)
        rec: dict = {"labels": labels, "printed": ref.tolist()}
        rec["r1"] = params.resp_for(m, params.charge_conformers(sp, m), "mk")["charges"]
        rec["r1_deviation"] = deviation(rec["r1"], ref)
        rec["choices"] = fit_choices(sp, m, ref)
        rec["choices_in_band"] = [
            f"{r}: {k}" for r, d in rec["choices"].items() for k, v in d.items() if in_band(v)
        ]
        rec["gas"] = {}
        for n in m["unique"]:
            (x,), (p,), (v,), _ = esp_data(m, [n], "mk")
            q = fit(m, [x], [p], [v])
            mine, theirs = esp_of(q, x, p, v), esp_of(ref, x, p, v)
            rec["gas"][n] = {"rms_r1_au": mine["rms_au"], "rms_printed_au": theirs["rms_au"], "scale_printed": theirs["scale"],
                             "ratio": theirs["rms_au"] / mine["rms_au"], "rel_rms_r1": mine["rms_au"] / float(np.sqrt((v**2).mean())),
                             "mu_r1_D": dipole(x, q), "mu_printed_D": dipole(x, ref),
                             "mu_qm_m062x_D": m["conformers"][n]["desc"]["mu_debye"]}  # fmt: skip
        (x,), (p,), (v,), _ = esp_data(m, [m["lowest"]], "mk")
        rec["modes_lowest"] = modes(m, x, p, v, ref)
        rec["mu_printed_on_snapshots_D"] = float(
            np.mean([dipole(s["xyz_com_angstrom"], ref) for s in snapshots(sp)])
        )
        rec["mu_qm_on_snapshots_D"] = float(np.mean([s["mu_debye"] for s in snapshots(sp)]))
        rec["mu_table9_D"] = TABLES["molecules"][sp]["mu_debye"]
        rec["probe"] = {}
        for k in ("gas", "pcm"):
            s = probe["steps"].get(f"{k}_{sp}")
            if s:
                u = np.array(s["esp_au"])
                own, theirs = esp_of(s["resp"], x, p, u), esp_of(ref, x, p, u)
                rec["probe"][k] = {
                    "mu_qm_D": s["mu_debye"], "mu_printed_D": dipole(x, ref), "ratio": theirs["rms_au"] / own["rms_au"],
                    "scale_printed": theirs["scale"], "resp": s["resp"], "resp_dense": s["resp_dense"],
                    "deviation": deviation(s["resp"], ref), "deviation_dense": deviation(s["resp_dense"], ref),
                    "deviation_restraint_x_1/6": deviation(fit(m, [x], [p], [u], 1 / 6), ref),
                    "in_band_dense": in_band(deviation(s["resp_dense"], ref)),
                    "dense_minus_1_per_A2_max_e": deviation(s["resp_dense"], s["resp"])[0],
                    "against_stored_esp_max_au": float(np.abs(u - v).max()) if k == "gas" else None}  # fmt: skip
                if k == "pcm":
                    r = rec["probe"][k]
                    r["rule"] = medium_rule(r["ratio"], r["mu_printed_D"], r["mu_qm_D"])
        out[sp] = rec
    s = probe["steps"].get("nod3_EC")
    if s:
        out["EC"]["probe"]["no_d3"] = {
            "rmsd_angstrom": s["rmsd_to_stored_angstrom"], "deviation": deviation(s["resp"], out["EC"]["printed"]),
            "change_max_e": deviation(s["resp"], probe["steps"]["gas_EC"]["resp"])[0]}  # fmt: skip
    return out


# --- polarizabilities --------------------------------------------------------------------------------------------
def response_matrix(x, alpha, a: float = THOLE_A) -> np.ndarray:
    """(3n, 3n) matrix R of the point-dipole limit of the Drude model, μ = R E: isotropic α_i (Å³) at x (Å), every pair
    coupled through φ(r) = S(r)/r with Thole's S = 1 − (1 + s r/2) exp(−s r), s = a/(α_i α_j)^(1/6) (spec §5.4: at full
    weight on bonded pairs too). a = inf switches the damping off; a = 0 the coupling."""
    n = len(alpha)
    m = np.zeros((n, 3, n, 3))
    for i in range(n):
        m[i, :, i, :] = np.eye(3) / alpha[i]
        for j in range(i):
            v = np.asarray(x[j]) - np.asarray(x[i])
            r = float(np.linalg.norm(v))
            u = np.outer(v, v) / r**2
            s = a / (alpha[i] * alpha[j]) ** (1 / 6)
            e = np.exp(-s * r) if np.isfinite(s) else 0.0
            s0 = 1 - (1 + s * r / 2) * e if np.isfinite(s) else 1.0
            s1 = s / 2 * (1 + s * r) * e if np.isfinite(s) else 0.0
            s2 = -(s**2) / 2 * s * r * e if np.isfinite(s) else 0.0
            d1 = s1 / r - s0 / r**2
            d2 = s2 / r - 2 * s1 / r**2 + 2 * s0 / r**3
            h = d2 * u + d1 / r * (np.eye(3) - u)  # ∇∇φ: the field at i of a unit dipole at j
            m[i, :, j, :] = m[j, :, i, :] = -h
    return np.linalg.inv(m.reshape(3 * n, 3 * n))


def model_tensor(x, alpha, a: float = THOLE_A) -> np.ndarray:
    n = len(alpha)
    return response_matrix(x, alpha, a).reshape(n, 3, n, 3).sum(axis=(0, 2))


def heavy_types(sp: str, m: dict) -> tuple[list[int], list[str], list[str]]:
    """Heavy atoms, their type for the fits (carbonyl C and O, ether O, one type per CHx label) and the label."""
    labels, _, _ = printed(sp, m)
    el = m["elements"]
    nb = c.neighbours(len(el), m["bonds"])
    heavy = [i for i, e in enumerate(el) if e != "H"]
    kind = []
    for i in heavy:
        n_o = sum(el[j] == "O" for j in nb[i])
        if el[i] == "O":
            kind.append("O carbonyl" if len(nb[i]) == 1 else "O ether")
        else:
            kind.append("C carbonyl" if n_o == 3 else f"CHx {labels[i]}")
    return heavy, kind, [labels[i] for i in heavy]


def lumped(values, m: dict, heavy) -> np.ndarray:
    return np.array(c.lump_hydrogens(values, m["elements"], m["bonds"]))[heavy]


def free_alpha() -> dict[str, float]:
    return {
        e: v["alpha_iso_au"]
        for e, v in json.loads((RESULTS / "r1_free_atoms.json").read_text())["atoms"].items()
    }


def split(
    d: dict, m: dict, free: dict, power: float = 1.0, fixed_h: float | None = None
) -> np.ndarray:
    """α-V of one structure; w = α_free (V/V_free)^power. fixed_h: H at that value (Å³), the rest split over the others."""
    el, v = m["elements"], np.array(d["mbis_volume_ratios"]) ** power
    if fixed_h is None:
        return np.array(c.alpha_volume_split(d["A_angstrom3"], el, v, free))
    h = np.array([e == "H" for e in el])
    w = np.where(h, 0.0, [free[e] for e in el] * v)
    return np.where(h, fixed_h, (d["A_angstrom3"] - fixed_h * h.sum()) * w / w.sum())


def by_type(values, kind) -> dict[str, float]:
    return {
        k: float(np.mean([v for v, q in zip(values, kind, strict=True) if q == k]))
        for k in dict.fromkeys(kind)
    }


def tensor_residual(p, types, kind, xs, qs) -> np.ndarray:
    al = np.array([p[types.index(k)] for k in kind])
    return np.array([(model_tensor(x, al) - q).ravel() / 3 for x, q in zip(xs, qs, strict=True)])


def rms(r) -> float:
    """RMS over the nine elements and over the structures (the residual carries the factor 1/3)."""
    return float(np.sqrt((np.asarray(r) ** 2).sum(axis=1).mean()))


def polarizabilities(free: dict) -> dict:
    out = {}
    for sp in SPECIES:
        m, snaps = minima(sp), snapshots(sp)
        _, _, ref_all = printed(sp, m)
        heavy, kind, labels = heavy_types(sp, m)
        ref = lumped(ref_all, m, heavy)
        per = np.array([lumped(split(d, m, free), m, heavy) for d in snaps])
        dev = per.mean(axis=0) / ref - 1
        rec: dict = {"labels": labels, "types": kind, "printed": ref.tolist(), "alpha_v": per.mean(axis=0).tolist(),
                     "deviation": dev.tolist(), "rms_deviation": float(np.sqrt((dev**2).mean())),
                     "deviation_min_over_snapshots": (per.min(axis=0) / ref - 1).tolist(),
                     "deviation_max_over_snapshots": (per.max(axis=0) / ref - 1).tolist(),
                     "sum_printed": float(ref.sum()), "sum_alpha_v": float(per.sum(axis=1).mean())}  # fmt: skip
        i_c, i_o = kind.index("C carbonyl"), kind.index("O carbonyl")
        have, want = per.mean(axis=0)[i_c] / per.mean(axis=0)[i_o], ref[i_c] / ref[i_o]
        rec["c_over_o"] = {"alpha_v": float(have), "printed": float(want), "free_atoms": free["C"] / free["O"],
                           "free_atoms_needed": float(free["C"] / free["O"] * want / have)}  # fmt: skip
        variants = {f"power {p:g}": {"power": p} for p in (0, 0.5, 1, 4 / 3)} | {
            "H fixed at 0.134": {"fixed_h": 0.134}
        }
        rec["variants"] = {}
        for name, kw in variants.items():
            v = (
                np.mean([lumped(split(d, m, free, **kw), m, heavy) for d in snaps], axis=0) / ref
                - 1
            )
            rec["variants"][name] = {
                "deviation": v.round(4).tolist(),
                "in_band": bool(np.abs(v).max() <= BAND_ALPHA),
            }
        # A7: the molecular tensors
        xs = [np.array(d["xyz_com_angstrom"])[heavy] for d in snaps]
        qs = [np.array(d["alpha_au"]) * A3 for d in snaps]
        types = list(dict.fromkeys(kind))
        pv = np.array([by_type(per.mean(axis=0), kind)[k] for k in types])
        pp = np.array([by_type(ref, kind)[k] for k in types])
        f = lambda p: tensor_residual(p, types, kind, xs, qs)  # noqa: B023
        h = 1e-4 * np.eye(len(types))
        jac = np.array([((f(pv + e) - f(pv - e)) / 2e-4).ravel() for e in h]).T / np.sqrt(len(xs))
        _, sv, vt = np.linalg.svd(jac, full_matrices=False)
        step = pp - pv
        softest = vt[-1] if len(sv) else None
        rec["tensor"] = {
            "types": types, "printed": pp.tolist(), "alpha_v": pv.tolist(),
            "rms_printed_A3": rms(f(pp)), "rms_alpha_v_A3": rms(f(pv)),
            "model_change_alpha_v_to_printed_A3": rms(f(pp) - f(pv)),
            "A_qm": float(np.mean([np.trace(q) / 3 for q in qs])),
            "A_model_printed": float(np.mean([np.trace(model_tensor(x, by(pp, types, kind))) / 3 for x in xs])),
            "A_model_alpha_v": float(np.mean([np.trace(model_tensor(x, by(pv, types, kind))) / 3 for x in xs])),
            "singular_values": sv.tolist(), "softest_direction": softest.tolist(),
            "cos_step_softest": float(abs(step @ softest) / np.linalg.norm(step))}  # fmt: skip
        rec["tensor"]["profile_c_carbonyl"] = profile(
            f, types, pv, "C carbonyl", (0.4, 0.6, 0.83, 1.0, 1.24, 1.6, 2.0)
        )
        out[sp] = rec
    return out


def by(p, types, kind) -> np.ndarray:
    return np.array([p[types.index(k)] for k in kind])


def profile(f, types, start, name: str, values) -> list[dict]:
    """The best RMS with one α held at each value and the others free (bounded to 0.01–6 Å³)."""
    i = types.index(name)
    rows = []
    for a in values:
        s = least_squares(
            lambda v, a=a: f(np.insert(v, i, a)).ravel(), np.delete(start, i), bounds=(0.01, 6)
        )
        rows.append(
            {"alpha": a, "others": np.round(s.x, 3).tolist(), "rms": rms(f(np.insert(s.x, i, a)))}
        )
    return rows


# --- the response to fields and to a nearby charge (probe_qm.json) ---------------------------------------------------
def induced_esp(x, alpha, pts, *, field=None, charge=None) -> np.ndarray:
    """ESP (hartree/e) at pts (Å) of the dipoles induced by a uniform field (a.u.) or by (charge in e, position in Å)."""
    n = len(alpha)
    b = c.BOHR_ANGSTROM
    if field is not None:
        e = np.tile(np.asarray(field, float), n)
    else:
        q, pos = charge
        d = (np.asarray(x) - np.asarray(pos)) / b
        e = (q * d / np.linalg.norm(d, axis=1)[:, None] ** 3).ravel()
    mu = (response_matrix(np.asarray(x) / b, np.asarray(alpha) / A3) @ e).reshape(n, 3)
    r = (np.asarray(pts)[:, None] - np.asarray(x)[None]) / b
    return np.einsum("kni,ni->k", r / np.linalg.norm(r, axis=2)[..., None] ** 3, mu)


def induction_energy(x, alpha, q: float, pos) -> float:
    """−½ μ·E of the dipoles induced by a charge q (e) at pos (Å), kcal/mol."""
    b = c.BOHR_ANGSTROM
    d = (np.asarray(x) - np.asarray(pos)) / b
    e = (q * d / np.linalg.norm(d, axis=1)[:, None] ** 3).ravel()
    return float(
        -0.5 * e @ response_matrix(np.asarray(x) / b, np.asarray(alpha) / A3) @ e * KCAL_PER_HARTREE
    )


def responses(probe: dict, alpha: dict) -> dict | None:
    steps = {k: v for k, v in probe["steps"].items() if k.startswith(("probe_", "field_"))}
    if not steps:
        return None
    m = minima("EC")
    (x,), (p,), (_,), _ = esp_data(m, [m["lowest"]], "mk")
    heavy, kind, _ = heavy_types("EC", m)
    types = list(dict.fromkeys(kind))
    ref = np.array(alpha["EC"]["tensor"]["printed"])
    ours = np.array(alpha["EC"]["tensor"]["alpha_v"])

    def model(par, s):
        kw = ({"charge": (s["charge_e"], s["position_angstrom"])} if "charge_e" in s
              else {"field": [s["field_au"] * (s["axis"] == k) for k in "xyz"]})  # fmt: skip
        return induced_esp(x[heavy], by(par, types, kind), p, **kw)

    out: dict = {
        "types": types,
        "steps": sorted(steps),
        "sets": {},
        "induction_energy_kcal_mol": {},
    }
    e0 = probe["steps"]["zero_EC"]["energy_hartree"]
    for k, s in steps.items():
        if "charge_e" in s:
            args = (s["charge_e"], s["position_angstrom"])
            out["induction_energy_kcal_mol"][k] = {
                "charge_e": s["charge_e"], "qm": (sum(s["energies_hartree"]) / 2 - e0) * KCAL_PER_HARTREE,
                "printed": induction_energy(x[heavy], by(ref, types, kind), *args),
                "alpha_v": induction_energy(x[heavy], by(ours, types, kind), *args)}  # fmt: skip
    # what the choice means for Li+: +1 e where the QM minimum of the Li+-EC curve has it, undamped
    scan = json.loads((RESULTS / "r1_li_scan_EC.json").read_text())["points"]
    r0 = next(
        s["r_angstrom"] for s in scan if s["orientation"] == "radial" and s["offset_angstrom"] == 0
    )
    i_o, i_c = heavy[kind.index("O carbonyl")], heavy[kind.index("C carbonyl")]
    pos = x[i_o] + r0 * (x[i_o] - x[i_c]) / np.linalg.norm(x[i_o] - x[i_c])
    out["li_at_minimum_kcal_mol"] = {"r_angstrom": r0, "printed": induction_energy(x[heavy], by(ref, types, kind), 1.0, pos),
                                     "alpha_v": induction_energy(x[heavy], by(ours, types, kind), 1.0, pos)}  # fmt: skip
    for tag, names in (("fields", [k for k in steps if k.startswith("field")]),
                       ("charges", [k for k in steps if k.startswith("probe")]), ("all", list(steps))):  # fmt: skip
        if not names:
            continue
        # every response weighted by its own size: relative residuals
        qm = {k: np.array(steps[k]["induced_esp_au"]) for k in names}
        size = {k: np.sqrt((v**2).mean()) for k, v in qm.items()}

        def f(par, names=names, qm=qm, size=size):
            return np.array(
                [(model(par, steps[k]) - qm[k]) / size[k] / np.sqrt(len(p)) for k in names]
            )

        best = least_squares(lambda v: f(v).ravel(), ours, bounds=(0.01, 6))
        rec = {"relative_rms_printed": rms(f(ref)), "relative_rms_alpha_v": rms(f(ours)),
               "best": dict(zip(types, best.x.round(3).tolist(), strict=True)), "relative_rms_best": rms(f(best.x)),
               "per_step": {k: {"printed": rms(f(ref, [k])), "alpha_v": rms(f(ours, [k])), "best": rms(f(best.x, [k]))} for k in names}}  # fmt: skip
        for t in ("C carbonyl", "O carbonyl"):
            i = types.index(t)
            lim = 1.1 * rec["relative_rms_best"]
            rec[f"range_10_percent {t}"] = [crossing(f, types, best.x, i, lim, s) for s in (-1, 1)]
        out["sets"][tag] = rec
    return out


def crossing(f, types, best, i: int, limit: float, sign: int) -> float:
    """How far α_i can go before the RMS, minimized over the other α, exceeds the limit (0.01 and 6 Å³ are the bounds)."""

    def at(a):
        s = least_squares(
            lambda v: f(np.insert(v, i, a)).ravel(), np.delete(best, i), bounds=(0.01, 6)
        )
        return rms(f(np.insert(s.x, i, a)))

    lo, hi = float(best[i]), 0.01 if sign < 0 else 6.0
    if at(hi) <= limit:
        return hi
    for _ in range(20):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if at(mid) <= limit else (lo, mid)
    return round(lo, 3)


def li_coulomb() -> dict:
    """Energy (kcal/mol) of +1 e on the O=C axis at the QM Li+-O distance in the field of the permanent charges, at R1's
    lowest minimum: what the choice of q' means for Li+ (no induction, no LJ)."""
    out = {}
    for sp in SPECIES:
        m = minima(sp)
        _, ref, _ = printed(sp, m)
        heavy, kind, _ = heavy_types(sp, m)
        x = np.array(m["conformers"][m["lowest"]]["esp"]["xyz_angstrom"])
        points = json.loads((RESULTS / f"r1_li_scan_{sp}.json").read_text())["points"]
        r0 = next(
            p["r_angstrom"]
            for p in points
            if p["orientation"] == "radial" and p["offset_angstrom"] == 0
        )
        i_o, i_c = heavy[kind.index("O carbonyl")], heavy[kind.index("C carbonyl")]
        pos = x[i_o] + r0 * (x[i_o] - x[i_c]) / np.linalg.norm(x[i_o] - x[i_c])
        inv = c.BOHR_ANGSTROM / np.linalg.norm(x - pos, axis=1) * KCAL_PER_HARTREE
        q = params.resp_for(m, params.charge_conformers(sp, m), "mk")["charges"]
        out[sp] = {"r_angstrom": r0, "printed": float(inv @ ref), "r1": float(inv @ np.array(q))}
    return out


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", type=Path, default=HERE / "result.json")
    a = ap.parse_args()
    probe = json.loads((HERE / "probe_qm.json").read_text())
    free = free_alpha()
    alpha = polarizabilities(free)
    res = {"bands": {"q": BAND_Q, "alpha": BAND_ALPHA}, "charges": charges(probe), "polarizabilities": alpha,
           "response_EC": responses(probe, alpha), "li_coulomb_kcal_mol": li_coulomb(), "new_qm": {"skipped": probe["skipped"],
           "wall_s": {k: v["wall_s"] for k, v in probe["steps"].items()}}}  # fmt: skip
    a.out.write_text(
        json.dumps(res, indent=1, ensure_ascii=False, default=float) + "\n", encoding="utf-8"
    )
    print(a.out.name, "written")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
