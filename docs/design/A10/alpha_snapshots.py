"""D8 evidence for A10 (docs/design/A10-raman.md, section of 2026-12-24), from QM data in git:

1. Zero order: how far does the QM α of a liquid geometry lie from the QM α of the minimum,
   rotated into the same frame? A model with ∂α/∂x = 0 (no Raman band at all) has this error,
   so a criterion on α_mol must lie below it to tell M-lin from no model.
2. Does the Drude model's molecular polarizability follow the QM polarizability across the
   same liquid geometries?
3. (2026-12-27, section 14) The held-out criterion of review item 2, as written (relative RMS
   of α_mol) and restated on the fluctuation (`fluctuation_error`), for the rigid α₀ (no
   band) and for R0's Drude α_mol.
4. (2026-12-27, section 14) Review item 2's permutations and conformers: how many snapshots
   need a relabelling of equivalent atoms (H on one heavy atom, F on P), how far the atoms
   then still lie from the reference, and which POL-R1 conformer each snapshot is nearest.

    ucmd-analysis/.venv/bin/python docs/design/A10/alpha_snapshots.py            # all tables
    ucmd-analysis/.venv/bin/python docs/design/A10/alpha_snapshots.py --self-test

Inputs, all in git: the POL-R1 snapshots (tools/qm/results/r1_snapshots_<SP>.json: 10 liquid
geometries per species from fixed-charge runs, full α tensors at M06-2X/aug-cc-pVTZ by finite
field) and the R0 parameters (OPLS&Pol as transcribed, docs/research/opls-pol/parameters.json:
atomic α in Å³, H lumped into the bonded heavy atom, Thole a = 2.6 for every atom,
polarizability.md §3). Species: EC, DMC, PF₆⁻ (their R0 atom labels follow from the bond
graph; EMC's two ester O and three C labels do not, VC is not in R0).

Model (mine; a reading of spec/system-package.md §5.4, not a printed equation): the linear
response of the §5.4 energy at fixed cores, to second order in the Drude displacements. The
four dipole-site terms of a pair give −μ_i·∇∇φ(r_ij)·μ_j with φ = S(r)/r,
S = 1 − (1 + s r/2) e^{−s r}, s = a_ij/(α_i α_j)^{1/6} (spec §5.4, OPLS&Pol SI Eqs. 15–16),
so μ_i = α_i (E + Σ_j ∇∇φ_ij μ_j) and α_mol = Σ_ij [(diag(1/α) − T)^{-1}]_ij with
T_ij = ∇∇φ(r_ij). Neglected: the second-order term of a Drude charge in the gradient of the
permanent field (intramolecular 1-4 and longer pairs). Point-dipole (Thole) limit; Gaussian
units with α as a polarizability volume (Å³) and r in Å.

Not test-first production code: a check for a design decision. Its own checks: --self-test.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
from ucmd_analysis import constants as c
from ucmd_analysis.raman_model import kabsch

ROOT = Path(__file__).resolve().parents[3]
BOHR3_IN_A3 = (c.BOHR_IN_NM * 10.0) ** 3
THOLE_A = 2.6  # OPLS&Pol, every atom (polarizability.md §3; spec §5.4 example)
MASS = {"H": 1.008, "C": 12.011, "O": 15.999, "F": 18.998, "P": 30.974}  # Kabsch weights only


def thole_tensor(d: np.ndarray, s: float) -> np.ndarray:
    """∇∇(S(r)/r) at separation d (Å), S = 1 − (1 + s r/2) e^{−s r}."""
    r = float(np.linalg.norm(d))
    u = d / r
    e = np.exp(-s * r)
    S = 1.0 - (1.0 + s * r / 2.0) * e
    dS = 0.5 * s * e * (1.0 + s * r)
    d2S = -0.5 * s**3 * r * e
    phi1 = dS / r - S / r**2
    phi2 = d2S / r - 2.0 * dS / r**2 + 2.0 * S / r**3
    uu = np.outer(u, u)
    return phi2 * uu + (phi1 / r) * (np.eye(3) - uu)


def molecular_alpha(x: np.ndarray, alpha: np.ndarray, a: float = THOLE_A) -> np.ndarray:
    """α_mol (3, 3) in Å³ of sites at x (n, 3) in Å with isotropic α (n,) in Å³ (α ≤ 0: none)."""
    idx = np.nonzero(alpha > 0)[0]
    al, r = alpha[idx], x[idx]
    n = len(idx)
    m = np.zeros((3 * n, 3 * n))
    for i in range(n):
        m[3 * i : 3 * i + 3, 3 * i : 3 * i + 3] = np.eye(3) / al[i]
        for j in range(n):
            if i != j:
                s = a / (al[i] * al[j]) ** (1.0 / 6.0)
                m[3 * i : 3 * i + 3, 3 * j : 3 * j + 3] = -thole_tensor(r[i] - r[j], s)
    return np.linalg.inv(m).reshape(n, 3, n, 3).sum(axis=(0, 2))


def r0_alpha(species: str, elements: list[str], bonds: list[list[int]]) -> np.ndarray:
    """R0 atomic α per atom (Å³), H lumped into its heavy atom, labels from the bond graph."""
    p = json.loads((ROOT / "docs/research/opls-pol/parameters.json").read_text())
    nb: list[list[int]] = [[] for _ in elements]
    for i, j in bonds:
        nb[i].append(j)
        nb[j].append(i)
    if species == "PF6":
        table = {a["label"]: a["alpha"] for a in p["ions"]["PF6-"]["atoms"]}
        label = {"P": "P", "F": "FP"}
        h = 0.0
        labels = [label[e] for e in elements]
    else:
        table = {a["label"]: a["alpha"] for a in p["molecules"][species]["atoms"]}
        # carbonyl O, ester/ring O, carbonyl C, the other C
        o1, o2, c3, c2 = {"EC": ("O22", "O21", "C22", "C21"),
                          "DMC": ("O52", "O51", "C52", "C51")}[species]  # fmt: skip
        h = table["H21" if species == "EC" else "H51"]
        labels = []
        for k, e in enumerate(elements):
            if e == "O":
                labels.append(o1 if len(nb[k]) == 1 else o2)
            elif e == "C":
                labels.append(c3 if sum(elements[j] == "O" for j in nb[k]) == 3 else c2)
            else:
                labels.append("H")
    out = np.zeros(len(elements))
    for k, e in enumerate(elements):
        if e != "H":
            out[k] = table[labels[k]] + h * sum(elements[j] == "H" for j in nb[k])
    return out


def compare(species: str) -> dict:
    snap = json.loads((ROOT / f"tools/qm/results/r1_snapshots_{species}.json").read_text())
    mini = json.loads((ROOT / f"tools/qm/results/r1_minima_{species}.json").read_text())
    el, bonds = snap["elements"], snap["bonds"]
    at = r0_alpha(species, el, bonds)
    m = np.array([MASS[e] for e in el])
    ref = np.array(mini["conformers"][mini["lowest"]]["desc"]["xyz_com_angstrom"])
    heavy = [(i, j) for i, j in bonds if el[i] != "H" and el[j] != "H"]
    qm, dr, length = [], [], []
    for s in snap["snapshots"].values():
        x = np.array(s["desc"]["xyz_com_angstrom"])
        rot = kabsch(ref, x, m)  # both tensors into the frame of the minimum, same rotation
        qm.append(rot.T @ (np.array(s["desc"]["alpha_au"]) * BOHR3_IN_A3) @ rot)
        dr.append(rot.T @ molecular_alpha(x, at) @ rot)
        length.append(sum(np.linalg.norm(x[i] - x[j]) for i, j in heavy))
    qm, dr, length = np.array(qm), np.array(dr), np.array(length)
    iu = np.triu_indices(3)
    dq = (qm - qm.mean(0))[:, iu[0], iu[1]].ravel()
    dd = (dr - dr.mean(0))[:, iu[0], iu[1]].ravel()
    iso_q, iso_d = (np.trace(t, axis1=1, axis2=2) / 3.0 for t in (qm, dr))
    return {
        "iso_qm": (iso_q.mean(), iso_q.std(ddof=1)),
        "iso_drude": (iso_d.mean(), iso_d.std(ddof=1)),
        "rms_fluct": (np.sqrt((dq**2).mean()), np.sqrt((dd**2).mean())),
        "corr_tensor": float(np.corrcoef(dq, dd)[0, 1]),
        "corr_iso": float(np.corrcoef(iso_q, iso_d)[0, 1]),
        "slope_iso_vs_bonds": (np.polyfit(length, iso_q, 1)[0], np.polyfit(length, iso_d, 1)[0]),
        "corr_iso_vs_bonds": (np.corrcoef(length, iso_q)[0, 1], np.corrcoef(length, iso_d)[0, 1]),
    }


def zero_order(species: str) -> tuple[float, float]:
    """Relative RMS (Frobenius) of α_snapshot − α_minimum and of α_snapshot − mean, both in the
    frame of the minimum (mass-weighted Kabsch), over the 10 snapshots; QM α only."""
    snap = json.loads((ROOT / f"tools/qm/results/r1_snapshots_{species}.json").read_text())
    mini = json.loads((ROOT / f"tools/qm/results/r1_minima_{species}.json").read_text())
    desc = mini["conformers"][mini["lowest"]]["desc"]
    ref, a_ref = np.array(desc["xyz_com_angstrom"]), np.array(desc["alpha_au"])
    m = np.array([MASS[e] for e in snap["elements"]])
    rows = []
    for s in snap["snapshots"].values():
        rot = kabsch(ref, np.array(s["desc"]["xyz_com_angstrom"]), m)
        rows.append(rot.T @ np.array(s["desc"]["alpha_au"]) @ rot)
    rows = np.array(rows)
    norm = np.linalg.norm(a_ref)
    d0 = np.sqrt(((rows - a_ref) ** 2).sum(axis=(1, 2)).mean()) / norm
    dm = np.sqrt(((rows - rows.mean(axis=0)) ** 2).sum(axis=(1, 2)).mean()) / norm
    return float(d0), float(dm)


def _frame_tensors(species: str) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """QM α and R0's Drude α_mol of the 10 snapshots, and the QM α of the minimum, all in Å³
    and in the frame of the minimum (identity labels, as in `compare`)."""
    snap = json.loads((ROOT / f"tools/qm/results/r1_snapshots_{species}.json").read_text())
    mini = json.loads((ROOT / f"tools/qm/results/r1_minima_{species}.json").read_text())
    el = snap["elements"]
    at = r0_alpha(species, el, snap["bonds"])
    m = np.array([MASS[e] for e in el])
    desc = mini["conformers"][mini["lowest"]]["desc"]
    ref = np.array(desc["xyz_com_angstrom"])
    qm, dr = [], []
    for s in snap["snapshots"].values():
        x = np.array(s["desc"]["xyz_com_angstrom"])
        rot = kabsch(ref, x, m)
        qm.append(rot.T @ (np.array(s["desc"]["alpha_au"]) * BOHR3_IN_A3) @ rot)
        dr.append(rot.T @ molecular_alpha(x, at) @ rot)
    return np.array(qm), np.array(dr), np.array(desc["alpha_au"]) * BOHR3_IN_A3


def fluctuation_error(qm: np.ndarray, model: np.ndarray) -> tuple[float, float]:
    """The restated held-out criterion (proposed, not approved; A10-raman.md §14): the error of
    a model's α fluctuation relative to the QM fluctuation over held-out geometries, isotropic
    and anisotropic part apart, each about its own set mean (a constant offset moves no band):

        E_iso = √(Σ_s (δᾱ_QM − δᾱ_M)² / Σ_s δᾱ_QM²),
        E_aniso = √(Σ_s ‖δβ_QM − δβ_M‖² / Σ_s ‖δβ_QM‖²)   (Frobenius norm, β traceless).

    A model without any vibrational band (∂α/∂x = 0, α constant) scores exactly 1, the
    model equal to QM 0. Tensors (S, 3, 3) in one frame."""

    def parts(t: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        d = t - t.mean(axis=0)
        iso = np.trace(d, axis1=1, axis2=2) / 3.0
        return iso, d - iso[:, None, None] * np.eye(3)

    iq, bq = parts(qm)
    im, bm = parts(model)
    e_iso = np.sqrt(np.sum((iq - im) ** 2) / np.sum(iq**2))
    e_aniso = np.sqrt(np.sum((bq - bm) ** 2) / np.sum(bq**2))
    return float(e_iso), float(e_aniso)


def criterion(species: str, n_boot: int = 2000, seed: int = 20261227) -> dict:
    """Old criterion (relative RMS of α_mol, polarizability-property.md §3) and the restated
    one (`fluctuation_error`) for the rigid α₀ of the minimum (no band) and for R0's Drude
    α_mol, with a bootstrap over the snapshots (16–84 %)."""
    qm, dr, a0 = _frame_tensors(species)
    rigid = np.broadcast_to(a0, qm.shape)

    def old(model: np.ndarray) -> float:
        num = np.sqrt(((qm - model) ** 2).sum(axis=(1, 2)).mean())
        return float(num / np.sqrt((qm**2).sum(axis=(1, 2)).mean()))

    rng = np.random.default_rng(seed)
    boot = []
    for _ in range(n_boot):
        pick = rng.integers(0, len(qm), len(qm))
        if np.ptp(np.trace(qm[pick], axis1=1, axis2=2)) == 0:
            continue  # a resample of one geometry has no fluctuation
        boot.append(fluctuation_error(qm[pick], dr[pick]))
    lo, hi = np.percentile(np.array(boot), [16, 84], axis=0)
    return {
        "old_rigid": old(rigid),
        "old_drude": old(dr),
        "new_rigid": fluctuation_error(qm, rigid),
        "new_drude": fluctuation_error(qm, dr),
        "new_drude_16_84": ((lo[0], hi[0]), (lo[1], hi[1])),
    }


def equivalent_groups(elements: list[str], bonds: list[list[int]]) -> list[list[int]]:
    """Atoms the M-lin model can mislabel: the H atoms bonded to one heavy atom, and the F
    atoms bonded to one P. Equivalence by the bond graph only [mine]."""
    nb: dict[int, list[int]] = {}
    for i, j in bonds:
        nb.setdefault(i, []).append(j)
        nb.setdefault(j, []).append(i)
    groups = []
    for centre, partners in sorted(nb.items()):
        for el in ("H", "F"):
            if el == "F" and elements[centre] != "P":
                continue
            g = sorted(k for k in partners if elements[k] == el and len(nb[k]) == 1)
            if len(g) > 1:
                groups.append(g)
    return groups


def best_labels(ref: np.ndarray, x: np.ndarray, m: np.ndarray, groups: list[list[int]],
                max_iter: int = 10) -> np.ndarray:  # fmt: skip
    """Labels p (x[p] matches ref) that minimise the mass-weighted RMSD after Kabsch, searched
    within each group over all permutations, Kabsch and assignment repeated until stable."""
    from itertools import permutations

    p = np.arange(len(x))
    for _ in range(max_iter):
        rot = kabsch(ref, x[p], m)
        y = (x[p] - m @ x[p] / m.sum()) @ rot  # into the frame of ref
        r = ref - m @ ref / m.sum()
        new = p.copy()
        for g in groups:
            best = min(permutations(g), key=lambda q: np.sum((y[list(q)] - r[g]) ** 2))
            new[g] = p[list(best)]
        if np.array_equal(new, p):
            break
        p = new
    return p


def _aligned(ref: np.ndarray, x: np.ndarray, m: np.ndarray) -> np.ndarray:
    rot = kabsch(ref, x, m)
    return (x - m @ x / m.sum()) @ rot - (ref - m @ ref / m.sum())


def _rmsd(ref: np.ndarray, x: np.ndarray, m: np.ndarray, groups: list[list[int]]) -> float:
    """Mass-weighted RMSD (Å) of x from ref after the best relabelling and Kabsch."""
    d = _aligned(ref, x[best_labels(ref, x, m, groups)], m)
    return float(np.sqrt(m @ (d**2).sum(axis=1) / m.sum()))


def permutation_check(species: str) -> dict:
    """For the 10 snapshots: how many need a relabelling of equivalent atoms before the
    single-reference M-lin model applies, the largest atom displacement from the minimum
    with the labels as stored and after the best relabelling (Å), and, for species with
    several conformers in POL-R1, which conformer each snapshot lies closest to."""
    snap = json.loads((ROOT / f"tools/qm/results/r1_snapshots_{species}.json").read_text())
    mini = json.loads((ROOT / f"tools/qm/results/r1_minima_{species}.json").read_text())
    el = snap["elements"]
    m = np.array([MASS[e] for e in el])
    groups = equivalent_groups(el, snap["bonds"])
    confs = {k: np.array(v["desc"]["xyz_com_angstrom"]) for k, v in mini["conformers"].items()
             if not v.get("duplicate_of")}  # fmt: skip
    ref = confs[mini["lowest"]]
    relabel, before, after, near_disp, nearest = 0, [], [], [], {}
    for s in snap["snapshots"].values():
        x = np.array(s["desc"]["xyz_com_angstrom"])
        p = best_labels(ref, x, m, groups)
        relabel += int(not np.array_equal(p, np.arange(len(x))))
        before.append(np.linalg.norm(_aligned(ref, x, m), axis=1).max())
        after.append(np.linalg.norm(_aligned(ref, x[p], m), axis=1).max())
        name = min(confs, key=lambda k, x=x: _rmsd(confs[k], x, m, groups))
        nearest[name] = nearest.get(name, 0) + 1
        q = best_labels(confs[name], x, m, groups)
        near_disp.append(np.linalg.norm(_aligned(confs[name], x[q], m), axis=1).max())
    return {
        "groups": [len(g) for g in groups],
        "relabelled": relabel,
        "n": len(snap["snapshots"]),
        "max_disp_stored": float(max(before)),
        "max_disp_best": float(max(after)),
        "median_max_disp_best": float(np.median(after)),
        "median_max_disp_nearest": float(np.median(near_disp)),
        "nearest_conformer": nearest if len(confs) > 1 else {},
        "lowest": mini["lowest"],
    }


def self_test() -> None:
    rng = np.random.default_rng(0)
    # 1. the closed-form tensor is the Hessian of S(r)/r (central differences)
    s, d, h = 1.7, np.array([0.9, -0.4, 1.3]), 1e-4

    def phi(v: np.ndarray) -> float:
        r = np.linalg.norm(v)
        return (1 - (1 + s * r / 2) * np.exp(-s * r)) / r

    num = np.empty((3, 3))
    for a in range(3):
        for b in range(3):
            ea, eb = np.eye(3)[a] * h, np.eye(3)[b] * h
            num[a, b] = (phi(d + ea + eb) - phi(d + ea - eb) - phi(d - ea + eb)
                         + phi(d - ea - eb)) / (4 * h * h)  # fmt: skip
    assert np.allclose(thole_tensor(d, s), num, atol=1e-6), "tensor != Hessian"
    # 2. far apart: additive
    x = np.array([[0.0, 0.0, 0.0], [0.0, 0.0, 200.0]])
    assert np.allclose(molecular_alpha(x, np.array([1.2, 0.7])), 1.9 * np.eye(3), atol=1e-6)
    # 3. no screening (a large): the two-point-dipole result (mine, from μ1 = α1(E + T μ2) and
    #    the reverse, with T = 2/r³ along the axis and −1/r³ across it)
    a1, a2, r = 1.2, 0.7, 2.5
    x = np.array([[0.0, 0.0, 0.0], [0.0, 0.0, r]])
    par = (a1 + a2 + 4 * a1 * a2 / r**3) / (1 - 4 * a1 * a2 / r**6)
    perp = (a1 + a2 - 2 * a1 * a2 / r**3) / (1 - a1 * a2 / r**6)
    assert np.allclose(molecular_alpha(x, np.array([a1, a2]), a=1e3), np.diag([perp, perp, par]))
    # 4. rotation covariance
    q, _ = np.linalg.qr(rng.normal(size=(3, 3)))
    x = rng.normal(size=(5, 3)) * 1.3
    al = rng.uniform(0.5, 1.8, size=5)
    assert np.allclose(molecular_alpha(x @ q.T, al), q @ molecular_alpha(x, al) @ q.T)
    # 5. the restated criterion: 0 for the QM tensors themselves, 1 for a constant model
    t = rng.normal(size=(10, 3, 3))
    t = t + t.transpose(0, 2, 1)
    assert np.allclose(fluctuation_error(t, t), (0.0, 0.0))
    assert np.allclose(fluctuation_error(t, np.broadcast_to(t[0], t.shape)), (1.0, 1.0))
    assert np.allclose(fluctuation_error(t, t + 5.0 * np.eye(3)), (0.0, 0.0))  # offset only
    # 6. relabelling: an O–C–CH3 fragment whose methyl turned by 120° (the H labels cycled
    #    against the frame that O and the C–C axis fix), then moved rigidly, is recovered;
    #    with the stored labels the H atoms sit about 1.8 Å from their reference places
    el = ["O", "C", "C", "H", "H", "H"]
    bonds = [[0, 1], [1, 2], [2, 3], [2, 4], [2, 5]]
    ang = 2 * np.pi * np.arange(3) / 3
    hs = np.stack([1.03 * np.cos(ang), 1.03 * np.sin(ang), np.full(3, 0.36)], axis=1)
    ref = np.vstack([[0.9, 0.0, -2.0], [0.0, 0.0, -1.5], [0.0, 0.0, 0.0], hs])
    mm = np.array([MASS[e] for e in el])
    q, _ = np.linalg.qr(rng.normal(size=(3, 3)))
    q *= np.sign(np.linalg.det(q))
    turned = ref[[0, 1, 2, 4, 5, 3]] @ q.T + 0.3
    assert equivalent_groups(el, bonds) == [[3, 4, 5]]
    assert np.linalg.norm(_aligned(ref, turned, mm), axis=1).max() > 1.0
    p = best_labels(ref, turned, mm, [[3, 4, 5]])
    assert np.allclose(_aligned(ref, turned[p], mm), 0.0, atol=1e-9)
    print("self-test passed (Hessian, additivity, two-dipole limit, rotation, criterion, labels)")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--self-test", action="store_true")
    if ap.parse_args().self_test:
        self_test()
        return 0
    print("species | rel RMS |α_snap − α_min| | rel RMS |α_snap − mean| (QM, frame of the minimum)")
    for sp in ("EC", "DMC", "EMC", "VC", "PF6"):
        d0, dm = zero_order(sp)
        print(f"{sp} | {100 * d0:.1f} % | {100 * dm:.1f} %")
    print()
    print(
        "species | iso α QM | iso α Drude R0 (Å³, mean ± sd, 10 snapshots) | rms δα QM / Drude "
        "| corr δα (6 comps) | corr δᾱ | dᾱ/dΣr_heavy QM / Drude (Å²) | corr(ᾱ, Σr) QM / Drude"
    )
    for sp in ("EC", "DMC", "PF6"):
        r = compare(sp)
        print(
            f"{sp} | {r['iso_qm'][0]:.3f} ± {r['iso_qm'][1]:.3f} | {r['iso_drude'][0]:.3f} ± "
            f"{r['iso_drude'][1]:.3f} | {r['rms_fluct'][0]:.3f} / {r['rms_fluct'][1]:.3f} | "
            f"{r['corr_tensor']:.2f} | {r['corr_iso']:.2f} | {r['slope_iso_vs_bonds'][0]:.2f} / "
            f"{r['slope_iso_vs_bonds'][1]:.2f} | {r['corr_iso_vs_bonds'][0]:.2f} / "
            f"{r['corr_iso_vs_bonds'][1]:.2f}"
        )
    print()
    print(
        "species | old: rel RMS α_mol, rigid α₀ / Drude R0 | restated E_iso, E_aniso: rigid α₀ "
        "| Drude R0 (16–84 % bootstrap over the 10 snapshots)"
    )
    for sp in ("EC", "DMC", "PF6"):
        r = criterion(sp)
        (il, ih), (al, ah) = r["new_drude_16_84"]
        print(
            f"{sp} | {100 * r['old_rigid']:.1f} % / {100 * r['old_drude']:.1f} % | "
            f"{r['new_rigid'][0]:.2f}, {r['new_rigid'][1]:.2f} | {r['new_drude'][0]:.2f} "
            f"({il:.2f}–{ih:.2f}), {r['new_drude'][1]:.2f} ({al:.2f}–{ah:.2f})"
        )
    print()
    print(
        "species | groups of equivalent atoms | snapshots relabelled | max displacement from "
        "the minimum, stored labels / best labels (Å) | median of the max: best labels / from the "
        "nearest conformer | nearest conformer"
    )
    for sp in ("EC", "EMC", "DMC", "VC", "PF6"):
        r = permutation_check(sp)
        near = ", ".join(f"{k} {v}" for k, v in sorted(r["nearest_conformer"].items())) or "—"
        print(
            f"{sp} | {r['groups']} | {r['relabelled']} of {r['n']} | {r['max_disp_stored']:.2f} / "
            f"{r['max_disp_best']:.2f} | {r['median_max_disp_best']:.2f} / "
            f"{r['median_max_disp_nearest']:.2f} | {near} "
            f"(lowest {r['lowest']})"
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
