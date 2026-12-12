"""Rigid-monomer dimer scans and Psi4 interaction energies for the LJ fit (layer 0, roadmap R5).

Primary route (c) of the R5/R6 design note (docs/design/R5-R6-qm-nonbonded-and-drude.md §2,
ADR 0024 draft): dispersion-corrected DFT interaction-energy curves of rigid monomer pairs
(EC, EMC, PF6-, ...), over seeded random orientations and COM--COM distances, are the data
the per-atom-type Lennard-Jones (sigma, epsilon) of lj_fit.py is fitted to. SAPT on a few
pairs is the later cross-check (Q8.1).

    docker run --rm -u "$(id -u):$(id -g)" -e HOME=/tmp -e USER=psi4 -v "$PWD:/work" -w /work \
        ucmd-psi4:1.9.1 python dimers.py --xyz-a EC.xyz --xyz-b EMC.xyz \
        --n-orient 8 --distances 2.8,3.2,3.6,4.0,4.5,5.0,5.5,6.0,7.0,8.0 --seed 1 \
        --method wb97x-d --basis def2-tzvpd --out dimers_EC_EMC.json   # copy script + XYZs in

--geometry-only writes the same JSON with null energies (runs on the host, no Psi4): the
scan is planned on the host and the energies are filled in inside the image.

Geometries: the monomers are rigid. Per orientation k two independent uniform rotations (one
per monomer, about its own centre of mass) and one uniform direction v are drawn; the dimer
at COM--COM distance d has monomer A centred at the origin and monomer B at d*v. Uniform
rotations are drawn as normalized 4-d Gaussian quaternions, which give the Haar-uniform
distribution on SO(3) (Shoemake, Graphics Gems III, 1992 [to be ledgered]); directions are
normalized 3-d Gaussians, uniform on the sphere. All draws come from one numpy
default_rng(seed): the same seed reproduces the scan bitwise. A geometry is rejected when
any interatomic distance is below min_contact_scale times the sum of the Bondi vdW radii
(same table as resp.py; Bondi 1964 [to be ledgered]) and counted in n_rejected.

interaction_energy_psi4 builds a two-fragment molecule (fragments separated by "--") and
calls psi4.energy(method, bsse_type=...); with bsse_type="cp" Psi4 returns the Boys--Bernardi
counterpoise-corrected interaction energy [to be checked against the Psi4 1.9.1 manual: the
bsse_type values, the "--" fragment input syntax, and that energy() returns the interaction
energy, not the total energy, in this mode]. "raw" subtracts the monomer energies in their
own bases by hand.

Psi4 is only importable inside the image, so every psi4 import sits inside the driver
functions; the scan generation (rotations, directions, rejection) is unit-tested on the
host without Psi4.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import time
from pathlib import Path

import numpy as np

# CODATA 2018 (spec/units.md): hartree energy 4.3597447222071e-18 J, N_A 6.02214076e23 /mol
KJMOL_PER_HARTREE = 4.3597447222071e-18 * 6.02214076e23 / 1e3
KCAL_IN_KJ = 4.184  # thermochemical calorie (exact)
KCALMOL_PER_HARTREE = KJMOL_PER_HARTREE / KCAL_IN_KJ

# Bondi vdW radii, Å (Bondi, J. Phys. Chem. 68, 441 (1964) [to be ledgered]); the same table
# as resp.py, duplicated so the script stays self-contained inside the image
VDW_RADII_ANG = {"H": 1.20, "C": 1.70, "N": 1.55, "O": 1.52, "F": 1.47, "P": 1.80, "Li": 1.82}

# conventional atomic weights (CIAAW abridged, amu), for the centre of mass; the same table
# as polarizability.py
MASSES_AMU = {"H": 1.008, "Li": 6.94, "C": 12.011, "O": 15.999, "F": 18.998, "P": 30.974}

FORMAT = "ucmd-dimer-scan"
FORMAT_VERSION = 1

# scan defaults [proposal, to be fixed by the author: design note Q8.3, 6-10 orientations x
# 8-12 distances per pair]
DEFAULT_N_ORIENT = 8
DEFAULT_DISTANCES_ANG = (2.8, 3.2, 3.6, 4.0, 4.5, 5.0, 5.5, 6.0, 7.0, 8.0)

Atom = tuple[str, float, float, float]


def read_xyz(path: Path) -> list[Atom]:
    lines = Path(path).read_text(encoding="utf-8").splitlines()
    n = int(lines[0])
    rows = map(str.split, lines[2 : 2 + n])
    return [(r[0].capitalize(), float(r[1]), float(r[2]), float(r[3])) for r in rows]


def _coords(atoms: list[Atom]) -> np.ndarray:
    return np.array([[x, y, z] for _, x, y, z in atoms], dtype=float)


def _check_elements(elements) -> None:
    for table, what in ((VDW_RADII_ANG, "vdW radius"), (MASSES_AMU, "mass")):
        for e in elements:
            if e not in table:
                raise ValueError(f"no {what} for element {e}")


def center_of_mass(coords, elements) -> np.ndarray:
    """Mass-weighted centre of the geometry (MASSES_AMU, CIAAW abridged)."""
    x = np.asarray(coords, dtype=float)
    m = np.array([MASSES_AMU[str(e).capitalize()] for e in elements], dtype=float)
    return (x * m[:, None]).sum(axis=0) / m.sum()


def _quat_to_matrix(q: np.ndarray) -> np.ndarray:
    """Unit quaternion (w, x, y, z) -> rotation matrix."""
    w, x, y, z = q
    return np.array(
        [
            [1 - 2 * (y * y + z * z), 2 * (x * y - w * z), 2 * (x * z + w * y)],
            [2 * (x * y + w * z), 1 - 2 * (x * x + z * z), 2 * (y * z - w * x)],
            [2 * (x * z - w * y), 2 * (y * z + w * x), 1 - 2 * (x * x + y * y)],
        ]
    )


def uniform_rotations(n: int, rng) -> np.ndarray:
    """n Haar-uniform rotation matrices on SO(3), (n, 3, 3).

    Drawn as normalized 4-d Gaussian quaternions: the normalized Gaussian is uniform on the
    unit sphere S3, and the quaternion map S3 -> SO(3) sends that to the Haar measure
    (Shoemake, Graphics Gems III, 1992 [to be ledgered]).
    """
    if n < 1:
        raise ValueError(f"n must be >= 1, got {n}")
    g = rng.normal(size=(n, 4))
    g /= np.linalg.norm(g, axis=1)[:, None]
    return np.stack([_quat_to_matrix(q) for q in g])


def uniform_directions(n: int, rng) -> np.ndarray:
    """n uniform directions on the unit sphere: normalized 3-d Gaussians."""
    if n < 1:
        raise ValueError(f"n must be >= 1, got {n}")
    g = rng.normal(size=(n, 3))
    return g / np.linalg.norm(g, axis=1)[:, None]


def min_interatomic(xa, xb) -> float:
    """Smallest A--B interatomic distance, Å."""
    a, b = np.asarray(xa, dtype=float), np.asarray(xb, dtype=float)
    return float(np.linalg.norm(a[:, None, :] - b[None, :, :], axis=2).min())


def _contact_ok(xa, xb, elements_a, elements_b, min_contact_scale: float) -> bool:
    """True unless any A--B distance is below min_contact_scale x (r_vdw,i + r_vdw,j)."""
    ra = np.array([VDW_RADII_ANG[e] for e in elements_a])
    rb = np.array([VDW_RADII_ANG[e] for e in elements_b])
    d = np.linalg.norm(xa[:, None, :] - xb[None, :, :], axis=2)
    return bool(np.all(d >= min_contact_scale * (ra[:, None] + rb[None, :])))


def dimer_scan(xyz_a, xyz_b, *, n_orient, distances_ang, seed, min_contact_scale=0.7) -> dict:
    """Rigid-monomer dimer geometries along seeded random COM--COM directions.

    xyz_a/xyz_b: lists of (element, x, y, z), Å. Per orientation k: one uniform rotation per
    monomer (about its own centre of mass) and one uniform direction v; the geometry at
    distance d has A centred at the origin and B at d*v. Geometries violating the
    min_contact_scale x Bondi-radii contact criterion are dropped and counted. Returns a dict
    with "geometries" (rows: orientation, distance_ang, xyz_a, xyz_b, min_distance_ang),
    the echo of the settings and n_rejected.
    """
    if n_orient < 1:
        raise ValueError(f"n_orient must be >= 1, got {n_orient}")
    distances = [float(d) for d in distances_ang]
    if not distances or min(distances) <= 0:
        raise ValueError(f"distances_ang must be positive, got {distances}")
    if min_contact_scale <= 0:
        raise ValueError(f"min_contact_scale must be positive, got {min_contact_scale}")
    atoms_a = [(str(el).capitalize(), float(x), float(y), float(z)) for el, x, y, z in xyz_a]
    atoms_b = [(str(el).capitalize(), float(x), float(y), float(z)) for el, x, y, z in xyz_b]
    el_a = [el for el, *_ in atoms_a]
    el_b = [el for el, *_ in atoms_b]
    _check_elements(el_a + el_b)
    ca = _coords(atoms_a) - center_of_mass(_coords(atoms_a), el_a)
    cb = _coords(atoms_b) - center_of_mass(_coords(atoms_b), el_b)
    rng = np.random.default_rng(seed)
    rot_a = uniform_rotations(n_orient, rng)
    rot_b = uniform_rotations(n_orient, rng)
    dirs = uniform_directions(n_orient, rng)
    geometries = []
    n_rejected = 0
    for k in range(n_orient):
        xa = (rot_a[k] @ ca.T).T
        xb0 = (rot_b[k] @ cb.T).T
        for d in distances:
            xb = xb0 + d * dirs[k]
            if _contact_ok(xa, xb, el_a, el_b, min_contact_scale):
                geometries.append(
                    {
                        "orientation": k,
                        "distance_ang": d,
                        "min_distance_ang": round(min_interatomic(xa, xb), 6),
                        "xyz_a": [[el_a[i], *xa[i]] for i in range(len(el_a))],
                        "xyz_b": [[el_b[i], *xb[i]] for i in range(len(el_b))],
                    }
                )
            else:
                n_rejected += 1
    return {
        "geometries": geometries,
        "n_orient": n_orient,
        "distances_ang": distances,
        "seed": int(seed),
        "min_contact_scale": float(min_contact_scale),
        "n_requested": n_orient * len(distances),
        "n_rejected": n_rejected,
        "elements_a": el_a,
        "elements_b": el_b,
    }


def sha256_inputs(xyz_a_text: str, xyz_b_text: str, method: str, basis: str, bsse: str,
                  seed: int, n_orient: int, distances, min_contact_scale: float) -> str:
    """Provenance hash over the two XYZ inputs and every scan/level parameter."""
    h = hashlib.sha256()
    for part in (xyz_a_text, xyz_b_text, method, basis, bsse, repr(seed), repr(n_orient),
                 repr(tuple(distances)), repr(min_contact_scale)):
        h.update(part.encode("utf-8"))
        h.update(b"\0")
    return h.hexdigest()


def read_scan(path) -> dict:
    """Read a dimer-scan JSON of this module; validates format and version."""
    data = json.loads(Path(path).read_text(encoding="utf-8"))
    if data.get("format") != FORMAT or data.get("format_version") != FORMAT_VERSION:
        raise ValueError(
            f"{path}: not a {FORMAT} v{FORMAT_VERSION} file "
            f"({data.get('format')} v{data.get('format_version')})"
        )
    return data


# --- Psi4 drivers (only run inside the ucmd-psi4 image; psi4 imported per function) ---


def _fragment(rows) -> str:
    return "\n".join(f"{el} {x:.8f} {y:.8f} {z:.8f}" for el, x, y, z in rows)


def interaction_energy_psi4(geom_a, geom_b, method, basis, bsse="cp", charge_a=0, charge_b=0):
    """Interaction energy (hartree) of one rigid dimer at METHOD/BASIS (scf_type df).

    bsse="cp"/"nocp": psi4.energy(method, bsse_type=bsse) on the two-fragment molecule
    [to be checked against the Psi4 1.9.1 manual: bsse_type values, "--" fragment syntax,
    and that energy() returns the interaction energy in this mode]. bsse="raw": E(dimer) -
    E(A) - E(B) in the monomer bases, by hand.
    """
    import psi4

    dimer = psi4.geometry(
        f"{charge_a} 1\n{_fragment(geom_a)}\n--\n{charge_b} 1\n{_fragment(geom_b)}\n"
        "units angstrom\nno_reorient\nno_com\nsymmetry c1\n"
    )
    psi4.set_options({"basis": basis, "scf_type": "df"})
    if bsse in ("cp", "nocp"):
        return float(psi4.energy(method, bsse_type=bsse, molecule=dimer))  # [to be checked]
    if bsse == "raw":
        e_d = float(psi4.energy(method, molecule=dimer))
        e_a = float(psi4.energy(method, molecule=psi4.geometry(
            f"{charge_a} 1\n{_fragment(geom_a)}\nunits angstrom\nsymmetry c1\n")))
        e_b = float(psi4.energy(method, molecule=psi4.geometry(
            f"{charge_b} 1\n{_fragment(geom_b)}\nunits angstrom\nsymmetry c1\n")))
        return e_d - e_a - e_b
    raise ValueError(f"bsse must be 'cp', 'nocp' or 'raw', got {bsse!r}")


def run(args: argparse.Namespace) -> dict:
    """Scan geometries (host-pure) + energies inside the image; writes the scan JSON."""
    atoms_a = read_xyz(args.xyz_a)
    atoms_b = read_xyz(args.xyz_b)
    distances = [float(s) for s in args.distances.split(",")]
    scan = dimer_scan(
        atoms_a, atoms_b, n_orient=args.n_orient, distances_ang=distances, seed=args.seed,
        min_contact_scale=args.min_contact_scale,
    )
    digest = sha256_inputs(
        args.xyz_a.read_text(encoding="utf-8"), args.xyz_b.read_text(encoding="utf-8"),
        args.method, args.basis, args.bsse, args.seed, args.n_orient, distances,
        args.min_contact_scale,
    )
    out = {
        "format": FORMAT,
        "format_version": FORMAT_VERSION,
        "name_a": args.name_a or args.xyz_a.stem,
        "name_b": args.name_b or args.xyz_b.stem,
        "family": f"{args.name_a or args.xyz_a.stem}-{args.name_b or args.xyz_b.stem}",
        "elements_a": scan["elements_a"],
        "elements_b": scan["elements_b"],
        "method": args.method,
        "basis": args.basis,
        "bsse": args.bsse,
        "charge_a": args.charge_a,
        "charge_b": args.charge_b,
        "scf_type": "df",
        "seed": args.seed,
        "n_orient": args.n_orient,
        "distances_ang": distances,
        "min_contact_scale": args.min_contact_scale,
        "n_requested": scan["n_requested"],
        "n_rejected": scan["n_rejected"],
        "sha256_inputs": digest,
        "psi4": None,
        "geometries": [
            {
                "orientation": g["orientation"],
                "distance_ang": g["distance_ang"],
                "min_distance_ang": g["min_distance_ang"],
                "e_int_hartree": None,
                "e_int_kcalmol": None,
                "xyz_a": g["xyz_a"],
                "xyz_b": g["xyz_b"],
            }
            for g in scan["geometries"]
        ],
    }
    if args.out.exists():  # resume: keep the energies already computed for the same scan
        old = read_scan(args.out)
        if old["sha256_inputs"] == digest:
            done = {(g["orientation"], g["distance_ang"]): g for g in old["geometries"]}
            for g in out["geometries"]:
                prev = done.get((g["orientation"], g["distance_ang"]))
                if prev is not None and prev["e_int_hartree"] is not None:
                    g["e_int_hartree"] = prev["e_int_hartree"]
                    g["e_int_kcalmol"] = prev["e_int_kcalmol"]
    args.out.write_text(json.dumps(out, indent=1) + "\n", encoding="utf-8")
    if args.geometry_only:
        return out
    import psi4

    psi4.set_num_threads(args.threads)
    psi4.set_memory(args.memory)
    psi4.core.set_output_file(str(args.out.with_suffix("")) + ".out", False)
    out["psi4"] = psi4.__version__
    t0 = time.time()
    for i, g in enumerate(out["geometries"]):
        if g["e_int_hartree"] is not None:
            continue
        e = interaction_energy_psi4(
            g["xyz_a"], g["xyz_b"], args.method, args.basis, bsse=args.bsse,
            charge_a=args.charge_a, charge_b=args.charge_b,
        )
        g["e_int_hartree"] = round(e, 10)
        g["e_int_kcalmol"] = round(e * KCALMOL_PER_HARTREE, 6)
        g["wall_s"] = round(time.time() - t0, 1)
        args.out.write_text(json.dumps(out, indent=1) + "\n", encoding="utf-8")
        psi4.core.clean()
    return out


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--xyz-a", type=Path, required=True, help="monomer A geometry")
    ap.add_argument("--xyz-b", type=Path, required=True, help="monomer B geometry")
    ap.add_argument("--name-a", default=None, help="molecule name of A (default: XYZ stem)")
    ap.add_argument("--name-b", default=None, help="molecule name of B (default: XYZ stem)")
    ap.add_argument("--n-orient", type=int, default=DEFAULT_N_ORIENT,
                    help="orientations per pair [proposal, design note Q8.3]")
    ap.add_argument("--distances", default=",".join(str(d) for d in DEFAULT_DISTANCES_ANG),
                    help="comma-separated COM-COM distances, Å [proposal, design note Q8.3]")
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--min-contact-scale", type=float, default=0.7,
                    help="reject contacts below this x (sum of Bondi radii)")
    ap.add_argument("--charge-a", type=int, default=0, help="-1 for PF6-")
    ap.add_argument("--charge-b", type=int, default=0, help="-1 for PF6-")
    ap.add_argument("--method", default="wb97x-d",
                    help="the T6 stage-1 functional [open question, design note Q8.1]")
    ap.add_argument("--basis", default="def2-tzvpd", help="the T6 single-point basis")
    ap.add_argument("--bsse", choices=("cp", "nocp", "raw"), default="cp",
                    help="counterpoise correction [to be checked against the Psi4 1.9.1 manual]")
    ap.add_argument("--geometry-only", action="store_true",
                    help="write the geometries with null energies (host, no Psi4)")
    ap.add_argument("--threads", type=int, default=16)
    ap.add_argument("--memory", default="20 GB")
    ap.add_argument("--out", type=Path, required=True, help="scan JSON, e.g. dimers_EC_EMC.json")
    args = ap.parse_args()
    run(args)


if __name__ == "__main__":
    main()
