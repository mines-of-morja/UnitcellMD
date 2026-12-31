"""Way A: normal modes from the PRINTED constants, in the units and the form of the original tables.

Own code, numpy only; it uses nothing of ucmd-builder, tools/oracle or ucmd-analysis. Energies in kcal/mol, lengths in angstrom,
masses in g/mol, harmonic terms K(x - x0)^2 as in OPLS/AMBER, torsions as OPLS Fourier series V1, V2, V3. Angles and torsions are
generated here from the bond graph, so a term that the package lacks would show.

    python modes.py OUT.json      # all molecules; python -m pytest test_modes.py

Sources of the constants (E1 of the README):
  SI24  OPLS-AA parameter files of Jorgensen et al., J. Phys. Chem. B 2024 (doi 10.1021/acs.jpcb.3c06602, SI .par/.sb), read as the
        moltemplate conversion oplsaa.lt (units real: K(x-x0)^2 in kcal/mol, as printed)
  P94   AMBER parm94.dat (Cornell 1995), K(x-x0)^2 in kcal/mol: C-O 570, CT-HC 340, CT-OS 320 are the same numbers
  LPG   printed only by LigParGen (GROMACS topology, k/2 form in kJ/mol); converted by hand here: K = k/(2*4.184)
  C12   explicit topology of the Caleman 2012 EC (virtualchemistry), same form as LPG
  CLP   il.ff of CL&P, header: "bond and angle force constants are in the form k/2 (x - x0)^2", kJ/mol, angstrom
"""

from __future__ import annotations

import json
import sys

import numpy as np

KCAL = 4184.0  # J
AVOGADRO = 6.02214076e23
E_CHARGE = 1.602176634e-19
EPS0 = 8.8541878128e-12
C_CM_S = 2.99792458e10
COULOMB = E_CHARGE**2 * AVOGADRO / (4 * np.pi * EPS0) * 1e10 / KCAL  # kcal/mol A / e^2 (332.06)
# 1 kcal/mol/A^2/(g/mol) in s^-2
OMEGA2 = KCAL / 1e-20 / 1e-3
KJ2 = 1.0 / (2 * 4.184)  # k/2 form in kJ -> K form in kcal

MASS = {"H": 1.008, "C": 12.011, "O": 15.999, "F": 18.998, "P": 30.974}

BOND = {  # K kcal/mol/A^2, r0 A, source
    "O-C": (570.0, 1.229, "SI24, P94"), "C-OS": (214.0, 1.327, "SI24"), "CT-OS": (320.0, 1.410, "SI24, P94"),
    "CT-CT": (268.0, 1.529, "SI24"), "CT-HC": (340.0, 1.090, "SI24, P94"), "CW-OS": (340.0, 1.360, "SI24 (furan)"),
    "CW-CW": (512.0, 1.375, "SI24"), "CW-HA": (367.0, 1.080, "SI24"), "P-F": (3100.0 * KJ2, 1.606, "CLP"),
}  # fmt: skip
ANGLE = {  # K kcal/mol/rad^2, theta0 deg
    "O-C-OS": (83.0, 123.4, "SI24"), "C-OS-CT": (83.0, 116.9, "SI24"), "C-OS-CW": (83.0, 116.9, "LPG"),
    "OS-C-OS": (586.848 * KJ2, 117.45, "LPG"), "CT-CT-OS": (50.0, 109.5, "SI24"), "HC-CT-HC": (33.0, 107.8, "SI24"),
    "HC-CT-OS": (35.0, 109.5, "SI24"), "CT-CT-HC": (37.5, 110.7, "SI24"), "CW-CW-OS": (70.0, 120.0, "LPG"),
    "CW-CW-HA": (35.0, 130.7, "SI24"), "HA-CW-OS": (35.0, 113.4, "LPG, GROMACS oplsaa.ff"), "F-P-F": (1165.0 * KJ2, 90.0, "CLP"),
}  # fmt: skip
TORSION = {  # V1, V2, V3 kcal/mol
    "C-OS-CT-HC": (0.0, 0.0, 0.198, "SI24"), "C-OS-CT-CT": (-1.220, -0.126, 0.422, "SI24"),
    "O-C-OS-CT": (0.0, 5.124, 0.0, "SI24"), "OS-C-OS-CT": (4.669, 5.124, 0.0, "SI24"),
    "HC-CT-CT-OS": (0.0, 0.0, 0.300, "SI24"), "HC-CT-CT-HC": (0.0, 0.0, 0.300, "SI24"),
    "O-C-OS-CW": (0.0, 7.25, 0.0, "LPG"), "OS-C-OS-CW": (0.0, 7.25, 0.0, "LPG"), "C-OS-CW-CW": (0.0, 7.25, 0.0, "LPG"),
    "C-OS-CW-HA": (0.0, 7.25, 0.0, "LPG"), "OS-CW-CW-OS": (-0.75, 1.5, 0.0, "LPG"), "HA-CW-CW-OS": (0.0, 7.25, 0.0, "LPG"),
    "HA-CW-CW-HA": (0.0, 10.75, 0.0, "SI24"),
}  # fmt: skip
# The simulated EC is the Caleman 2012 one: it takes O-C-OS for the ring angle, 5.0 kcal/mol for both ester torsions.
EC_ANGLE = {"OS-C-OS": (83.0, 123.4, "C12")}
EC_TORSION = {"O-C-OS-CT": (0.0, 5.0, 0.0, "C12"), "OS-C-OS-CT": (0.0, 5.0, 0.0, "C12"),
              "HC-CT-CT-OS": (0.0, 0.0, 0.468, "C12"), "OS-CT-CT-OS": (-0.550, 0.0, 0.0, "C12, SI24")}  # fmt: skip
IMPROPER_C, IMPROPER_CW = 10.5, 2.5  # K(1 - cos 2 phi) kcal/mol, SI24

LJ = {"O": (2.96, 0.21), "C": (3.55, 0.07), "OS": (2.90, 0.14), "CT": (3.50, 0.066), "HC": (2.50, 0.030),
      "CW": (3.55, 0.07), "HA": (2.42, 0.030), "P": (3.74, 0.2), "F": (3.12, 0.061)}  # fmt: skip
LJ_EC = {"O": (2.96, 0.21), "C": (3.75, 0.105), "OS": (3.00, 0.17), "CT": (3.50, 0.066), "HC": (2.42, 0.015)}

# type, charge, start geometry (A); the charges are the printed ones of LigParGen (DMC, EMC, VC), C12 (EC), CLP (PF6)
MOLECULES = {
    "EC": {
        "atoms": [("O", -0.5, (2.752, -0.195, -0.01)), ("C", 0.86, (1.489, -0.121, 0.166)), ("OS", -0.45, (0.738, 0.972, 0.569)),
               ("CT", 0.21, (-0.526, 0.808, -0.082)), ("CT", 0.21, (-0.729, -0.706, -0.005)), ("OS", -0.45, (0.587, -1.179, -0.025)),
               ("HC", 0.03, (-1.328, 1.359, 0.407)), ("HC", 0.03, (-0.454, 1.099, -1.15)), ("HC", 0.03, (-1.335, -1.054, -0.844)),
               ("HC", 0.03, (-1.195, -0.983, 0.975))],
        "bonds": [(0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (5, 1), (3, 6), (3, 7), (4, 8), (4, 9)],
        "impropers": [], "angle": EC_ANGLE, "torsion": EC_TORSION, "lj": LJ_EC},
    "DMC": {
        "atoms": [("C", 0.586247, (0.018, -0.092, 0.395)), ("OS", -0.327755, (-1.231, -0.593, 0.06)), ("O", -0.530169, (0.092, 1.137, 0.625)),
               ("OS", -0.327763, (1.148, -0.881, 0.48)), ("CT", -0.019406, (2.383, -0.296, 0.826)), ("CT", -0.019411, (-2.396, 0.182, -0.034)),
               ("HC", 0.106376, (-2.224, 1.241, -0.258)), ("HC", 0.106376, (-3.007, -0.244, -0.881)), ("HC", 0.106376, (-3.04, 0.034, 0.878)),
               ("HC", 0.106376, (2.42, -0.002, 1.914)), ("HC", 0.106376, (2.631, 0.577, 0.182)), ("HC", 0.106377, (3.205, -1.061, 0.726))],
        "bonds": [(1, 0), (2, 0), (3, 0), (4, 3), (5, 1), (6, 5), (7, 5), (8, 5), (9, 4), (10, 4), (11, 4)],
        "impropers": [(2, 0, 1, 3, IMPROPER_C)]},
    "EMC": {
        "atoms": [("C", 0.588387, (0.564, -0.146, -0.255)), ("OS", -0.334983, (-0.454, 0.04, -1.159)), ("O", -0.530852, (0.316, -0.683, 0.833)),
               ("OS", -0.32865, (1.849, 0.251, -0.534)), ("CT", -0.01942, (2.944, 0.097, 0.335)), ("CT", 0.043527, (-1.748, -0.369, -0.856)),
               ("CT", -0.280381, (-2.2, 0.374, 0.386)), ("HC", 0.101799, (-3.275, 0.615, 0.314)), ("HC", 0.101799, (-1.633, 1.323, 0.508)),
               ("HC", 0.101799, (-1.945, -0.258, 1.248)), ("HC", 0.119856, (-1.87, -1.464, -0.741)), ("HC", 0.119856, (-2.406, -0.033, -1.712)),
               ("HC", 0.105754, (3.168, -0.951, 0.584)), ("HC", 0.105754, (3.838, 0.501, -0.218)), ("HC", 0.105755, (2.853, 0.702, 1.266))],
        "bonds": [(1, 0), (2, 0), (3, 0), (4, 3), (5, 1), (6, 5), (7, 6), (8, 6), (9, 6), (10, 5), (11, 5), (12, 4), (13, 4), (14, 4)],
        "impropers": [(2, 0, 1, 3, IMPROPER_C)]},
    "VC": {
        "atoms": [("C", 0.529968, (1.27, -0.02, 0.01)), ("O", -0.380868, (2.53, -0.07, 0.01)), ("OS", -0.232281, (0.49, -1.08, 0.04)),
               ("CW", -0.094084, (-0.78, -0.68, 0.02)), ("CW", -0.09408, (-0.76, 0.7, -0.03)), ("OS", -0.232281, (0.5, 1.06, -0.04)),
               ("HA", 0.251814, (-1.68, -1.3, 0.04)), ("HA", 0.251812, (-1.59, 1.39, -0.06))],
        "bonds": [(1, 0), (2, 0), (3, 2), (4, 3), (5, 4), (6, 3), (7, 4), (5, 0)],
        "impropers": [(1, 0, 2, 5, IMPROPER_C), (2, 3, 4, 6, IMPROPER_CW), (3, 4, 5, 7, IMPROPER_CW)]},
    "PF6": {
        "atoms": [("P", 1.34, (0, 0, 0)), ("F", -0.39, (1.606, 0, 0)), ("F", -0.39, (-1.606, 0, 0)), ("F", -0.39, (0, 1.606, 0)),
               ("F", -0.39, (0, -1.606, 0)), ("F", -0.39, (0, 0, 1.606)), ("F", -0.39, (0, 0, -1.606))],
        "bonds": [(0, k) for k in range(1, 7)], "impropers": []},
}  # fmt: skip


# LigParGen writes the improper of DMC and EMC in its own atom order, (OS, C, O, OS) instead of (O, C, OS, OS) as in OPLS/GROMACS.
for _n in ("DMC", "EMC"):
    MOLECULES[_n + "_lpg"] = dict(MOLECULES[_n], impropers=[(1, 0, 2, 3, IMPROPER_C)])


def element(kind: str) -> str:
    return {"OS": "O", "CT": "C", "CW": "C", "HC": "H", "HA": "H"}.get(kind, kind)


def lookup(table: dict, extra: dict, kinds: list[str]):
    for key in ("-".join(kinds), "-".join(reversed(kinds))):
        for t in (extra, table):
            if key in t:
                return t[key]
    raise KeyError("-".join(kinds))


def terms(mol: dict, start=None) -> dict:
    kinds = [a[0] for a in mol["atoms"]]
    x = np.array([a[2] for a in mol["atoms"]] if start is None else start, float)
    n = len(kinds)
    nb = [set() for _ in range(n)]
    for i, j in mol["bonds"]:
        nb[i].add(j)
        nb[j].add(i)
    bonds = [(i, j, *lookup(BOND, {}, [kinds[i], kinds[j]])[:2]) for i, j in mol["bonds"]]
    angles, torsions, near = [], [], {(min(i, j), max(i, j)) for i, j in mol["bonds"]}
    for j in range(n):
        for i in nb[j]:
            for k in nb[j]:
                if i < k:
                    near.add((i, k))
                    if kinds[j] == "P" and np.linalg.norm(x[i] + x[k]) < 0.5:
                        continue  # trans F-P-F: il.ff keeps the 90 degree angles only
                    kk, t0, _ = lookup(ANGLE, mol.get("angle", {}), [kinds[i], kinds[j], kinds[k]])
                    angles.append((i, j, k, kk, np.radians(t0)))
    p14 = set()
    for j, k in mol["bonds"]:
        for i in nb[j] - {k}:
            for m in nb[k] - {j}:
                if i != m:
                    torsions.append((i, j, k, m, *lookup(TORSION, mol.get("torsion", {}), [kinds[q] for q in (i, j, k, m)])[:3]))
                    p14.add((min(i, m), max(i, m)))
    pairs = [(i, j, 0.5 if (i, j) in p14 else 1.0) for i in range(n) for j in range(i + 1, n) if (i, j) not in near]
    q = [a[1] for a in mol["atoms"]]
    lj = mol.get("lj", LJ)
    nonb = [(i, j, s * COULOMB * q[i] * q[j], np.sqrt(lj[kinds[i]][0] * lj[kinds[j]][0]), s * np.sqrt(lj[kinds[i]][1] * lj[kinds[j]][1]))
            for i, j, s in pairs]  # fmt: skip
    return {"x": x, "m": np.array([MASS[element(k)] for k in kinds]), "bonds": bonds, "angles": angles, "torsions": torsions,
                "impropers": mol["impropers"], "nonb": nonb}  # fmt: skip


def dot(a, b):
    return (a * b).sum(-1)


def energy(x: np.ndarray, t: dict):
    """kcal/mol; analytic in x (no abs, no conj), so a complex step gives the exact gradient."""
    e = 0.0
    for i, j, k, r0 in t["bonds"]:
        d = x[i] - x[j]
        e += k * (np.sqrt(dot(d, d)) - r0) ** 2
    for i, j, l, k, t0 in t["angles"]:
        a, b = x[i] - x[j], x[l] - x[j]
        c = dot(a, b) / np.sqrt(dot(a, a) * dot(b, b))
        e += k * (np.arccos(c) - t0) ** 2
    for i, j, k, l, v1, v2, v3 in t["torsions"]:
        c = cos_phi(x, i, j, k, l)
        e += 0.5 * (v1 * (1 + c) + v2 * (2 - 2 * c * c) + v3 * (1 + 4 * c**3 - 3 * c))
    for i, j, k, l, v in t["impropers"]:
        c = cos_phi(x, i, j, k, l)
        e += v * (2 - 2 * c * c)  # K(1 - cos 2 phi)
    for i, j, qq, s, eps in t["nonb"]:
        d = x[i] - x[j]
        r2 = dot(d, d)
        u = (s * s / r2) ** 3
        e += qq / np.sqrt(r2) + 4 * eps * (u * u - u)
    return e


def cos_phi(x, i, j, k, l):
    """cos of the IUPAC dihedral (trans = 180 degrees)."""
    b1, b2, b3 = x[j] - x[i], x[k] - x[j], x[l] - x[k]
    n1, n2 = np.cross(b1, b2), np.cross(b2, b3)
    return dot(n1, n2) / np.sqrt(dot(n1, n1) * dot(n2, n2))


def gradients(xs: np.ndarray, t: dict) -> np.ndarray:
    """Gradients (B, 3n) of B geometries xs (B, n, 3), one complex step per coordinate, all at once."""
    nb, n = xs.shape[0], xs.shape[1]
    z = np.repeat(xs[:, None].astype(complex), 3 * n, axis=1)  # (B, 3n, n, 3)
    for a in range(3 * n):
        z[:, a, a // 3, a % 3] += 1e-30j
    return energy(np.moveaxis(z, 2, 0), t).imag.reshape(nb, 3 * n) / 1e-30


def gradient(x: np.ndarray, t: dict) -> np.ndarray:
    return gradients(x[None], t)[0]


def hessian(x: np.ndarray, t: dict, h: float = 1e-4) -> np.ndarray:
    n = x.size
    d = h * np.eye(n).reshape(n, -1, 3)
    out = (gradients(x + d, t) - gradients(x - d, t)) / (2 * h)
    return 0.5 * (out + out.T)


def minimise(x: np.ndarray, grad, hess, max_iter: int = 400) -> np.ndarray:
    """Damped Newton: |eigenvalues| of the Hessian, zero modes left alone, steps of at most 0.05 A."""
    for _ in range(max_iter):
        g = grad(x)
        if np.abs(g).max() < 1e-9:
            return x
        w, v = np.linalg.eigh(hess(x))
        keep = np.abs(w) > 1e-6 * np.abs(w).max()
        s = -v[:, keep] @ ((v[:, keep].T @ g) / np.abs(w[keep]))
        s *= min(1.0, 0.05 / np.abs(s).max())
        x = x + s.reshape(-1, 3)
    raise RuntimeError(f"no minimum: |g| max {np.abs(g).max():.2e}")


def modes(hess: np.ndarray, m: np.ndarray, to_s2: float) -> tuple[np.ndarray, np.ndarray]:
    """(wavenumbers in cm^-1, mass-weighted eigenvectors in rows); imaginary ones come out negative."""
    w = np.repeat(m, 3) ** -0.5
    lam, v = np.linalg.eigh(hess * w[:, None] * w[None, :])
    return np.sign(lam) * np.sqrt(np.abs(lam) * to_s2) / (2 * np.pi * C_CM_S), v.T


def solve(name: str, start=None):
    t = terms(MOLECULES[name], start)
    x = minimise(t["x"], lambda y: gradient(y, t), lambda y: hessian(y, t))
    nu, v = modes(hessian(x, t), t["m"], OMEGA2)
    return t, x, nu, v


def main() -> int:
    out = {"coulomb_kcal_A_e2": COULOMB, "molecules": {}}
    for name in MOLECULES:
        t, x, nu, v = solve(name)
        phi = [round(float(np.degrees(np.arccos(np.clip(cos_phi(x, *q[:4]), -1, 1)))), 1) for q in t["torsions"]
               if not {MOLECULES[name]["atoms"][q[0]][0], MOLECULES[name]["atoms"][q[3]][0]} & {"HC", "HA"}]  # fmt: skip
        out["molecules"][name] = {"heavy_dihedrals_deg": phi, "n_angles": len(t["angles"]), "n_torsions": len(t["torsions"]), "x_A": x.tolist(), "nu_cm1": nu.tolist(),
                                  "vectors": v.round(6).tolist()}  # fmt: skip
        print(
            name,
            "angles",
            len(t["angles"]),
            "torsions",
            len(t["torsions"]),
            "heavy dihedrals",
            phi,
            "| zero:",
            np.round(nu[:6], 3),
            "\n  ",
            np.round(nu[6:], 1),
        )
    with open(sys.argv[1], "w") as f:
        json.dump(out, f)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
