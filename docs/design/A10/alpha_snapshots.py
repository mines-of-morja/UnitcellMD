"""D8 evidence for A10 (docs/design/A10-raman.md, section of 2026-12-24), from QM data in git:

1. Zero order: how far does the QM α of a liquid geometry lie from the QM α of the minimum,
   rotated into the same frame? A model with ∂α/∂x = 0 (no Raman band at all) has this error,
   so a criterion on α_mol must lie below it to tell M-lin from no model.
2. Does the Drude model's molecular polarizability follow the QM polarizability across the
   same liquid geometries?

    ucmd-analysis/.venv/bin/python docs/design/A10/alpha_snapshots.py            # both tables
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
    print("self-test passed (Hessian, additivity, two-dipole limit, rotation)")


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
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
