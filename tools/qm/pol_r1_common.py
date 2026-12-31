"""POL-R1 helpers without Psi4: constants, species inputs, Merz–Kollman points, RESP, the α split,
SI Eq. 14 and conformer geometry. Design: docs/design/POL-R1-qm-inputs.md (merged as #57).

Used by pol_r1_monomer.py and li_scan.py (inside the Psi4 image), by pol_r1_inputs.py and
pol_r1_params.py (on the host) and by test_pol_r1.py. NumPy only.

Units: Å, e, D and Å³ at the interfaces (the units of the design and of the paper's tables);
atomic units inside the RESP fit (ESP in hartree/e, distances in bohr), as RESP is defined.
"""

from __future__ import annotations

import math
from collections.abc import Sequence

import numpy as np

# CODATA 2018 (spec/units.md). Derived here, never typed rounded elsewhere.
BOHR_ANGSTROM = 0.529177210903
E_CHARGE_C = 1.602176634e-19
C_LIGHT_M_S = 299792458.0
K_B_J_K = 1.380649e-23
N_A = 6.02214076e23
HARTREE_J = 4.3597447222071e-18
DEBYE_CM = 1e-21 / C_LIGHT_M_S
DEBYE_PER_EBOHR = E_CHARGE_C * BOHR_ANGSTROM * 1e-10 / DEBYE_CM  # ≈ 2.5417
ANGSTROM3_PER_BOHR3 = BOHR_ANGSTROM**3
KJMOL_PER_HARTREE = HARTREE_J * N_A / 1e3

# --- the design's fixed numbers (each with its place in the design) -----------------------------
# §2.3: central differences at F = ±0.001 a.u.; the check at 0.002 a.u.
FIELD_AU = 0.001
FIELD_CHECK_AU = 0.002
# §2.2: RESP restraint (Bayly et al., J. Phys. Chem. 97, 10269 (1993)): stage 1 a = 0.0005,
# stage 2 a = 0.001 on the CH2/CH3 carbons, b = 0.1 e; hydrogens unrestrained (RESP's default).
RESP_A1, RESP_A2, RESP_B = 0.0005, 0.001, 0.1
# §2.2: four shells at 1.4, 1.6, 1.8, 2.0 × the vdW radii, about 1 point per Å²
MK_SHELLS = (1.4, 1.6, 1.8, 2.0)
MK_DENSITY_PER_A2 = 1.0
# Merz–Kollman radii (Å) of H, C, N, O: U. C. Singh, P. A. Kollman, J. Comput. Chem. 5, 129
# (1984), as named in design §2.2 (the paper itself is "to be read", see README "POL-R1").
# The set has no F and P; for those the shells use Mantina et al. 2009 (qcelemental, in the image).
MK_RADII_ANGSTROM = {"H": 1.20, "C": 1.50, "N": 1.50, "O": 1.40}
# §4: SI Eq. 14 of Wang & Wu (2026), with r in Å, A in Å³, μ in D
EQ14_C0, EQ14_C1 = 0.25, 0.11
# §2.4: Boltzmann weights of the conformer minima at 298.15 K
T_BOLTZMANN_K = 298.15

# species of the target electrolyte (LiPF6 in EC:DMC:EMC + VC) and of the design (PC)
TARGET_SPECIES = ("EC", "DMC", "EMC", "VC", "Li", "PF6")


# --- graph -------------------------------------------------------------------------------------
def neighbours(n: int, bonds: Sequence[Sequence[int]]) -> list[list[int]]:
    nb: list[list[int]] = [[] for _ in range(n)]
    for i, j in bonds:
        nb[i].append(j)
        nb[j].append(i)
    return nb


def topological_classes(elements: Sequence[str], bonds: Sequence[Sequence[int]]) -> list[int]:
    """Class index per atom: atoms with the same element whose neighbourhoods are the same to any
    depth (colour refinement) share a class. EC's four H, two CH2 carbons, two ring O."""
    n = len(elements)
    nb = neighbours(n, bonds)
    labels = list(elements)
    for _ in range(n + 1):
        sig = [(labels[i], tuple(sorted(labels[j] for j in nb[i]))) for i in range(n)]
        index = {s: k for k, s in enumerate(sorted(set(sig), key=repr))}
        new = [f"c{index[s]}" for s in sig]
        if len(set(new)) == len(set(labels)):
            labels = new
            break
        labels = new
    first: dict[str, int] = {}
    return [first.setdefault(lab, len(first)) for lab in labels]


def ch_groups(elements: Sequence[str], bonds: Sequence[Sequence[int]]) -> list[int]:
    """Atoms of the CH2 and CH3 groups (the carbon and its hydrogens): what RESP stage 2 refits."""
    nb = neighbours(len(elements), bonds)
    out: set[int] = set()
    for i, e in enumerate(elements):
        if e != "C":
            continue
        hs = [j for j in nb[i] if elements[j] == "H"]
        if len(hs) >= 2:
            out.add(i)
            out.update(hs)
    return sorted(out)


def lump_hydrogens(values: Sequence[float], elements: Sequence[str], bonds) -> list[float]:
    """Per-atom values with each H's value added to its one heavy neighbour; H entries become 0.
    How the model carries α (SI Note 2: H lumped into the heavy atom)."""
    nb = neighbours(len(elements), bonds)
    out = [float(v) for v in values]
    for i, e in enumerate(elements):
        if e != "H":
            continue
        heavy = [j for j in nb[i] if elements[j] != "H"]
        if len(heavy) != 1:
            raise ValueError(f"H atom {i} has {len(heavy)} heavy neighbours, expected 1")
        out[heavy[0]] += out[i]
        out[i] = 0.0
    return out


# --- Merz–Kollman points -----------------------------------------------------------------------
def fibonacci_sphere(n: int) -> np.ndarray:
    """n nearly uniform unit vectors (deterministic)."""
    k = np.arange(n) + 0.5
    z = 1.0 - 2.0 * k / n
    r = np.sqrt(1.0 - z * z)
    phi = math.pi * (3.0 - math.sqrt(5.0)) * k
    return np.column_stack([r * np.cos(phi), r * np.sin(phi), z])


def mk_points(
    xyz: np.ndarray,
    radii: Sequence[float],
    shells: Sequence[float] = MK_SHELLS,
    density: float = MK_DENSITY_PER_A2,
) -> np.ndarray:
    """Merz–Kollman points (Å): per shell factor f, points on the sphere f·r_i around each atom,
    `density` per Å², kept where they lie outside every atom's sphere of the same shell."""
    xyz = np.asarray(xyz, float)
    radii = np.asarray(radii, float)
    pts = []
    for f in shells:
        for i, ri in enumerate(radii):
            r = f * ri
            n = max(1, round(density * 4.0 * math.pi * r * r))
            p = xyz[i] + r * fibonacci_sphere(n)
            d = np.linalg.norm(p[:, None, :] - xyz[None, :, :], axis=2)
            keep = np.all(d >= f * radii[None, :] - 1e-9, axis=1)
            pts.append(p[keep])
    return np.vstack(pts)


# --- RESP --------------------------------------------------------------------------------------
def _design(xyz_list, pts_list) -> list[np.ndarray]:
    """Inverse distances (1/bohr) from points to atoms, per conformer."""
    out = []
    for xyz, pts in zip(xyz_list, pts_list, strict=True):
        d = np.linalg.norm(np.asarray(pts)[:, None, :] - np.asarray(xyz)[None, :, :], axis=2)
        out.append(1.0 / (d / BOHR_ANGSTROM))
    return out


def resp_stage(
    xyz_list: Sequence[np.ndarray],
    pts_list: Sequence[np.ndarray],
    esp_list: Sequence[np.ndarray],
    total_charge: float,
    groups: Sequence[int],
    free: Sequence[bool],
    fixed: np.ndarray | None,
    restrain: Sequence[float],
    b: float = RESP_B,
    tol: float = 1e-10,
    max_iter: int = 500,
    design: Sequence[np.ndarray] | None = None,
) -> np.ndarray:
    """One RESP stage (Bayly 1993): minimise Σ_k (V_k − Σ_i q_i/r_ki)² + Σ_i a_i (√(q_i² + b²) − b)
    over all conformers at once, with Σ q = total_charge exactly.

    groups[i]: atoms with the same group index carry the same charge (equivalence).
    free[i]: False freezes atom i at fixed[i]. A group must be all free or all frozen.
    restrain[i]: a_i (0 for no restraint). Positions in Å, ESP in hartree/e, charges in e.
    design: the potential at the points per unit charge, per conformer (1/bohr), for a model whose potential is linear in q but
    not that of point charges alone. Default: 1/r. No parameter of ours uses it
    (studies/2026-12-31_r1-qprime-selfdipoles, a candidate).
    The hyperbolic restraint is solved by Bayly's iteration (its derivative linearised at q)."""
    n = len(groups)
    a_rows = _design(xyz_list, pts_list) if design is None else list(design)
    amat = sum(r.T @ r for r in a_rows)
    bvec = sum(r.T @ np.asarray(v) for r, v in zip(a_rows, esp_list, strict=True))
    fixed = np.zeros(n) if fixed is None else np.asarray(fixed, float)
    free_groups = sorted({groups[i] for i in range(n) if free[i]})
    for gi in free_groups:
        members = [i for i in range(n) if groups[i] == gi]
        if not all(free[i] for i in members):
            raise ValueError(f"group {gi} mixes free and frozen atoms")
    if not free_groups:
        return fixed.copy()
    col = {g: k for k, g in enumerate(free_groups)}
    t = np.zeros((n, len(free_groups)))  # q = t p + q_fixed
    for i in range(n):
        if free[i]:
            t[i, col[groups[i]]] = 1.0
    q_fix = np.where(free, 0.0, fixed)
    m = len(free_groups)
    restrain = np.asarray(restrain, float)
    q = fixed.copy()
    q[np.asarray(free)] = 0.0
    for _ in range(max_iter):
        w = restrain / np.sqrt(q * q + b * b)  # linearised restraint, per atom
        h = t.T @ (amat + np.diag(w)) @ t
        g = t.T @ (bvec - amat @ q_fix)
        ones = t.sum(axis=0)  # Σ q over atoms of each group
        kkt = np.zeros((m + 1, m + 1))
        kkt[:m, :m] = h
        kkt[:m, m] = ones
        kkt[m, :m] = ones
        rhs = np.concatenate([g, [total_charge - q_fix.sum()]])
        p = np.linalg.solve(kkt, rhs)[:m]
        q_new = t @ p + q_fix
        if np.max(np.abs(q_new - q)) < tol:
            return q_new
        q = q_new
    raise RuntimeError("RESP iteration did not converge")


def resp_two_stage(
    elements: Sequence[str],
    bonds,
    xyz_list: Sequence[np.ndarray],
    pts_list: Sequence[np.ndarray],
    esp_list: Sequence[np.ndarray],
    total_charge: float,
    restrained: bool = True,
    design: Sequence[np.ndarray] | None = None,
) -> dict:
    """Design §2.2: stage 1 restrains the heavy atoms with a = 0.0005, the CH2/CH3 groups unequivalenced;
    stage 2 refits the CH2/CH3 groups (a = 0.001 on their carbons) with the other charges frozen.
    Topologically equivalent atoms are equal in the result. With restrained = False both stages run
    without the hyperbolic restraint (PF₆⁻ in R1, UnitcellMD#76). design: see resp_stage."""
    n = len(elements)
    topo = topological_classes(elements, bonds)
    ch = set(ch_groups(elements, bonds))
    heavy = np.array([e != "H" for e in elements])
    # stage 1: equivalence for atoms outside CH groups; each CH-group atom on its own
    g1 = [topo[i] if i not in ch else max(topo) + 1 + i for i in range(n)]
    q1 = resp_stage(xyz_list, pts_list, esp_list, total_charge, g1, [True] * n, None,
                    np.where(heavy, RESP_A1 if restrained else 0.0, 0.0), design=design)  # fmt: skip
    if not ch:
        return {"charges": q1.tolist(), "stage1": q1.tolist(), "classes": topo}
    free = [i in ch for i in range(n)]
    a2 = RESP_A2 if restrained else 0.0
    restr = np.array([a2 if (i in ch and elements[i] == "C") else 0.0 for i in range(n)])
    q2 = resp_stage(xyz_list, pts_list, esp_list, total_charge, topo, free, q1, restr, design=design)
    return {"charges": q2.tolist(), "stage1": q1.tolist(), "classes": topo}


CHARGE_DECIMALS = 6  # the parameter file stores q' to 10⁻⁶ e


def round_charges(charges: Sequence[float], classes: Sequence[int], total: float) -> list[float]:
    """The charges on the 10⁻⁶ e grid with Σ q = total exactly and equal charges within a class.

    Rounding atom by atom moves the sum by up to half a unit per atom (DMC and EC −1, VC +1, PF₆⁻
    −3 · 10⁻⁶ e). Of all grid sets with the right sum this returns the closest one: the least
    Σ_atoms (q_i − q_i^fit)². A class of n equivalent atoms moves as a whole and shifts the sum by n
    units, so the sum is corrected in whole classes (a knapsack over the classes, done in integers).

    ValueError if equivalent atoms differ by more than 10⁻⁹ e, if the fit misses the total by more
    than rounding can (half a unit per atom), or if no set of whole classes reaches the total."""
    scale = 10**CHARGE_DECIMALS
    members: dict[int, list[int]] = {}
    for i, k in enumerate(classes):
        members.setdefault(k, []).append(i)
    q = [float(x) for x in charges]
    if any(max(q[i] for i in m) - min(q[i] for i in m) > 1e-9 for m in members.values()):
        raise ValueError("equivalent atoms differ in charge")
    if abs(sum(q) - total) > 0.5 * len(q) / scale:
        raise ValueError(f"the charges sum to {sum(q)}, not to {total}: not a rounding error")
    x = {k: scale * sum(q[i] for i in m) / len(m) for k, m in members.items()}
    near = {k: round(v) for k, v in x.items()}
    short = round(total * scale) - sum(near[k] * len(m) for k, m in members.items())
    # best[s] = (cost, shifts so far) of the classes seen, for a sum shifted by s units. |short| is
    # at most len(q)/2; a larger shift of one class only pays back what another one overshoots.
    reach = abs(short) + max(len(m) for m in members.values())
    best: dict[int, tuple[float, tuple[int, ...]]] = {0: (0.0, ())}
    for k, m in members.items():
        new: dict[int, tuple[float, tuple[int, ...]]] = {}
        for s, (cost, shifts) in best.items():
            for d in range(-reach, reach + 1):
                t = s + d * len(m)
                w = cost + len(m) * (near[k] + d - x[k]) ** 2
                if t not in new or w < new[t][0]:
                    new[t] = (w, (*shifts, d))
        best = new
    if short not in best:
        raise ValueError(f"equivalent atoms cannot carry a total of {total} e in steps of 1e-{CHARGE_DECIMALS} e")
    out = [0.0] * len(q)
    for (k, m), d in zip(members.items(), best[short][1], strict=True):
        for i in m:
            out[i] = (near[k] + d) / scale
    return out


def esp_rms(xyz, pts, esp, q) -> float:
    """RMS (hartree/e) of the fitted charges' ESP against the QM ESP."""
    (r,) = _design([xyz], [pts])
    return float(np.sqrt(np.mean((r @ np.asarray(q) - np.asarray(esp)) ** 2)))


# --- polarizability ----------------------------------------------------------------------------
def alpha_from_dipoles(mu_plus: np.ndarray, mu_minus: np.ndarray, lam: float) -> np.ndarray:
    """α_ab (a.u.) from SCF dipoles under Psi4's perturb_dipole = ±λ e_b. Psi4 adds +λ·μ to the
    Hamiltonian, so the field is −λ (design §2.3; the water probe of 2026-12-12 gave dμ/dλ < 0):
    α_ab = −[μ_a(+λ e_b) − μ_a(−λ e_b)]/(2λ). mu_plus[b] is the dipole (a.u.) at +λ e_b."""
    a = -(np.asarray(mu_plus) - np.asarray(mu_minus)).T / (2.0 * lam)
    return a


def alpha_volume_split(
    a_mol: float, elements: Sequence[str], volume_ratios: Sequence[float], alpha_free: dict
) -> list[float]:
    """Design §2.3, method α-V: α_i = A w_i / Σ w_j, w_i = α_i^free V_i/V_i^free."""
    w = np.array([alpha_free[e] * v for e, v in zip(elements, volume_ratios, strict=True)])
    if np.any(w <= 0):
        raise ValueError("non-positive weight in the α split")
    return (a_mol * w / w.sum()).tolist()


def k_lj_eq14(
    r_com: float, a_k: float, a_s: float, q_k: float, q_s: float, mu_k: float, mu_s: float,
    c0: float = EQ14_C0, c1: float = EQ14_C1,
) -> float:  # fmt: skip
    """SI Eq. 14 (Wang & Wu 2026): K = [1 + c0 r² (Qk² As + Qs² Ak)/(Ak As)
    + c1 (μk² As + μs² Ak)/(Ak As)]⁻¹, r in Å, A in Å³, μ in D, Q in e."""
    den = a_k * a_s
    return 1.0 / (
        1.0 + c0 * r_com**2 * (q_k**2 * a_s + q_s**2 * a_k) / den
        + c1 * (mu_k**2 * a_s + mu_s**2 * a_k) / den
    )  # fmt: skip


def boltzmann_weights(e_hartree: Sequence[float], t_k: float = T_BOLTZMANN_K) -> list[float]:
    e = np.asarray(e_hartree, float)
    beta = HARTREE_J / (K_B_J_K * t_k)
    w = np.exp(-(e - e.min()) * beta)
    return (w / w.sum()).tolist()


# --- geometry ----------------------------------------------------------------------------------
def side_of(n: int, bonds, j: int, k: int) -> list[int]:
    """Atoms on k's side of the bond j–k (k included), found without crossing the bond."""
    nb = neighbours(n, bonds)
    seen, stack = {k}, [k]
    while stack:
        a = stack.pop()
        for b in nb[a]:
            if (a, b) in ((k, j),) or b in seen:
                continue
            seen.add(b)
            stack.append(b)
    if j in seen:
        raise ValueError(f"bond {j}-{k} is in a ring")
    return sorted(seen)


def dihedral(xyz: np.ndarray, i: int, j: int, k: int, m: int) -> float:
    """Dihedral angle i-j-k-m in degrees (IUPAC sign)."""
    p = np.asarray(xyz, float)
    b0, b1, b2 = p[i] - p[j], p[k] - p[j], p[m] - p[k]
    b1n = b1 / np.linalg.norm(b1)
    v = b0 - b0 @ b1n * b1n
    w = b2 - b2 @ b1n * b1n
    return math.degrees(math.atan2(np.cross(b1n, v) @ w, v @ w))


def set_dihedral(xyz: np.ndarray, bonds, i: int, j: int, k: int, m: int, deg: float) -> np.ndarray:
    """Rotate k's side of the bond j–k so that the dihedral i-j-k-m becomes `deg`."""
    p = np.array(xyz, float)
    moving = side_of(len(p), bonds, j, k)
    theta = math.radians(deg - dihedral(p, i, j, k, m))
    axis = (p[k] - p[j]) / np.linalg.norm(p[k] - p[j])
    c, s = math.cos(theta), math.sin(theta)
    kx = np.array([[0, -axis[2], axis[1]], [axis[2], 0, -axis[0]], [-axis[1], axis[0], 0]])
    rot = np.eye(3) + s * kx + (1 - c) * kx @ kx
    p[moving] = (p[moving] - p[k]) @ rot.T + p[k]
    return p


def kabsch_rmsd(a: np.ndarray, b: np.ndarray) -> float:
    """RMSD (Å) of two conformations of the same atoms after optimal superposition."""
    a = np.asarray(a, float) - np.mean(a, axis=0)
    b = np.asarray(b, float) - np.mean(b, axis=0)
    u, _, vt = np.linalg.svd(a.T @ b)
    d = np.sign(np.linalg.det(u @ vt))
    r = u @ np.diag([1.0, 1.0, d]) @ vt
    return float(np.sqrt(np.mean(np.sum((a @ r - b) ** 2, axis=1))))


def carbonate_dihedrals(elements: Sequence[str], bonds) -> list[tuple[int, int, int, int]]:
    """For a linear carbonate: the dihedrals O=C–O–C(alkyl) of both ether O, then C–O–C–C of an
    ethyl group (if any). Rings give no rotatable dihedral."""
    nb = neighbours(len(elements), bonds)
    out = []
    for c in range(len(elements)):
        os_ = [o for o in nb[c] if elements[o] == "O"]
        if elements[c] != "C" or len(os_) != 3:
            continue
        carbonyl = [o for o in os_ if len(nb[o]) == 1]
        ethers = [o for o in os_ if len(nb[o]) == 2]
        if len(carbonyl) != 1:
            continue
        chain = []
        for o in ethers:
            try:
                side_of(len(elements), bonds, c, o)
            except ValueError:
                continue  # ring
            chain.append(o)
        for o in chain:
            out.append((carbonyl[0], c, o, next(a for a in nb[o] if a != c)))
        for o in chain:
            alk = next(a for a in nb[o] if a != c)
            nxt = [a for a in nb[alk] if elements[a] == "C"]
            if nxt:
                out.append((c, o, alk, nxt[0]))
    return out


# --- Li⁺ curves (design §3.3) ------------------------------------------------------------------
# offsets (Å) from the QM minimum r0, δCCSD(T) points and the held-out δ point of design §3.3/§3.2
SCAN_OFFSETS_A = (-0.25, -0.15, -0.08, 0.0, 0.10, 0.25, 0.45, 0.75, 1.25, 2.00)
DELTA_OFFSETS_A = (-0.15, 0.0, 1.25)
HELDOUT_DELTA_OFFSET_A = 0.45
OFFAXIS_DEG = 30.0  # §3.5 L5


def parse_complex_xyz(text: str) -> tuple[int, list[str], np.ndarray]:
    """Psi4 save_string_xyz form ("charge mult" line, then one atom per line, Li first)."""
    lines = [ln.split() for ln in text.splitlines() if ln.strip()]
    charge = int(lines[0][0])
    el = [a[0].capitalize() for a in lines[1:]]
    xyz = np.array([[float(v) for v in a[1:4]] for a in lines[1:]])
    if el[0] != "Li" or "Li" in el[1:]:
        raise ValueError("the complex must hold exactly one Li, first")
    return charge, el, xyz


def scan_anchor(el: Sequence[str], xyz: np.ndarray) -> int:
    """The atom Li⁺ moves away from: the O nearest to Li (the carbonyl O of the complexes) or, for
    PF₆⁻ (no O), the P atom (design §3.3: "PF₆⁻ along Li–P")."""
    if "O" in el:
        os_ = [i for i, e in enumerate(el) if e == "O"]
        return min(os_, key=lambda i: np.linalg.norm(xyz[i] - xyz[0]))
    ps = [i for i, e in enumerate(el) if e == "P"]
    if len(ps) != 1:
        raise ValueError("no O and not exactly one P: no scan anchor")
    return ps[0]


def rotate(v: np.ndarray, axis: np.ndarray, deg: float) -> np.ndarray:
    axis = axis / np.linalg.norm(axis)
    t = math.radians(deg)
    return v * math.cos(t) + np.cross(axis, v) * math.sin(t) + axis * (axis @ v) * (1 - math.cos(t))


def scan_geometry(el, xyz, offset: float, orientation: str = "radial") -> tuple[np.ndarray, float]:
    """The complex with Li⁺ moved to r0 + offset from the anchor; the partner stays rigid.
    orientation "radial" keeps the anchor→Li direction; "inplane+"/"inplane-"/"outofplane" turn it
    by OFFAXIS_DEG about the anchor (in or out of the plane of the anchor's bonded neighbourhood:
    for a carbonate the plane of O=C and the two ether O). Returns (xyz, r)."""
    xyz = np.array(xyz, float)
    a = scan_anchor(el, xyz)
    u = xyz[0] - xyz[a]
    r0 = float(np.linalg.norm(u))
    u /= r0
    if orientation != "radial":
        # the carbonate plane: anchor O, its C and that C's other two O neighbours
        cidx = min((i for i, e in enumerate(el) if e == "C"), key=lambda i: np.linalg.norm(xyz[i] - xyz[a]))
        others = sorted((i for i, e in enumerate(el) if e == "O" and i != a),
                        key=lambda i: np.linalg.norm(xyz[i] - xyz[cidx]))[:2]  # fmt: skip
        n = np.cross(xyz[others[0]] - xyz[cidx], xyz[others[1]] - xyz[cidx])
        n /= np.linalg.norm(n)
        if orientation == "inplane+":
            u = rotate(u, n, OFFAXIS_DEG)
        elif orientation == "inplane-":
            u = rotate(u, n, -OFFAXIS_DEG)
        elif orientation == "outofplane":
            u = rotate(u, np.cross(n, u), OFFAXIS_DEG)
        else:
            raise ValueError(f"unknown orientation {orientation}")
    r = r0 + offset
    xyz[0] = xyz[a] + r * u
    return xyz, r


def dimer_string(el, xyz, partner_charge: int) -> str:
    """Psi4 two-fragment geometry Li⁺ | partner, as ai1_common.li_dimer_geometry writes it."""
    line = "{:2s} {:>16.10f} {:>16.10f} {:>16.10f}".format
    return "\n".join(["1 1", line("Li", *xyz[0]), "--", f"{partner_charge} 1",
                      *[line(e, *x) for e, x in zip(el[1:], xyz[1:], strict=True)],
                      "units angstrom", "symmetry c1", "no_reorient", "no_com"])  # fmt: skip


def interpolate_delta(offsets: Sequence[float], deltas: Sequence[float], x: float) -> float:
    """δCCSD(T) at offset x: piecewise linear between the δ points, constant beyond the outer
    ones (design §3.2)."""
    o = np.asarray(offsets, float)
    d = np.asarray(deltas, float)
    order = np.argsort(o)
    return float(np.interp(x, o[order], d[order]))
