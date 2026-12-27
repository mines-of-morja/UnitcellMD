"""Slopes of ln rho and ln dH_vap of neat EMC with respect to 14 force-field parameters, from fluctuations.

Method, checks and what the result is for: README.md. Three steps, because the two venvs hold different packages;
run.sh calls them in order:

    ucmd-analysis/.venv/bin/python gradient.py extract --work DIR      # frames and thermo rows -> DIR/<run>.npz
    tools/oracle/.venv/bin/python  gradient.py energies --work DIR     # dU/dtheta of every frame -> DIR/<run>.du.npz
    ucmd-analysis/.venv/bin/python gradient.py slopes --work DIR --out result/gradient.json

Units: nm, kJ/mol, e, K (spec/units.md).
"""

from __future__ import annotations

import argparse
import dataclasses
import hashlib
import json
import math
import os
import subprocess
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).absolute().parent
ROOT = HERE.parents[1]
STUDIES = Path(os.environ.get("UCMD_STUDIES") or ROOT / "studies")
RUNS = Path(os.environ.get("UCMD_RUNS_DIR") or Path.home() / "ucmd-runs")  # where runs_on_ext4.sh moves run data
LIQUID = "2026-12-07_sc7-step1a"
GAS_PACKAGES = "2026-12-07_sc7-step1a-gas/packages"
MAP = ROOT / "studies/2026-12-07_sc7-step1a/result/step1a.json"
TAGS = ("e100", "e085", "e070")  # SC-7's map points: every EMC epsilon x 1.00, 0.85, 0.70
SEEDS = (1, 2, 3)

T_K = 298.15
CUTOFF_NM, EWALD_TOLERANCE = 1.4, 1e-5  # SC-7's run_template
SKIP_PS = 500.0  # SC-7's window, liquid and gas
FRAMES = {"liquid": 150, "gas": 950}  # one frame per 10 ps after the skip: 2 ns and 10 ns runs
LIQUID_BLOCKS, GAS_BLOCKS_PER_SEED = 10, 5

CLASSES = ("carbonyl_C", "carbonyl_O", "ester_O", "alkyl_C", "H")
CHARGE_MODES = ("charge_scale", "q_carbonyl_C_from_O", "q_carbonyl_C_from_ester_O", "q_alkyl_H_from_C")
KNOBS = (*(f"eps_{c}" for c in CLASSES), *(f"sigma_{c}" for c in CLASSES), *CHARGE_MODES)
DQ = 0.05  # e. The Coulomb energy is quadratic in the charges, so the central difference is exact for any step
ENERGY_CHECK = 0.02  # README "Checks": of the SD of U over the run


# -- the molecule -----------------------------------------------------------------------------------------------------


def atom_classes(molecule: dict) -> np.ndarray:
    """Index into CLASSES of every template atom, from elements and bonds (not from names)."""
    element = [a["element"] for a in molecule["atoms"]]
    bonded: list[list[str]] = [[] for _ in element]
    for b in molecule["bonds"]:
        i, j = b["atoms"]
        bonded[i].append(element[j])
        bonded[j].append(element[i])
    out = []
    for e, nb in zip(element, bonded, strict=True):
        name = {"H": "H", "O": "carbonyl_O" if len(nb) == 1 else "ester_O"}.get(e)
        if e == "C":
            name = "carbonyl_C" if nb.count("O") == 3 else "alkyl_C"
        out.append(CLASSES.index(name))
    return np.array(out)


def charge_directions(molecule: dict, classes: np.ndarray) -> dict[str, np.ndarray]:
    """dq/dtheta of the three transfers, in e per e, for one molecule. Each sums to zero.

    +1 e on the carbonyl C, taken from the carbonyl O or in halves from the two ester O; or, for every C-H bond, +1 e on
    the H, taken from its C.
    """
    at = {c: np.flatnonzero(classes == k) for k, c in enumerate(CLASSES)}
    out = {k: np.zeros(len(classes)) for k in CHARGE_MODES[1:]}
    out["q_carbonyl_C_from_O"][at["carbonyl_C"]] = 1.0
    out["q_carbonyl_C_from_O"][at["carbonyl_O"]] = -1.0
    out["q_carbonyl_C_from_ester_O"][at["carbonyl_C"]] = 1.0
    out["q_carbonyl_C_from_ester_O"][at["ester_O"]] = -1.0 / len(at["ester_O"])
    for b in molecule["bonds"]:
        for h, c in (b["atoms"], b["atoms"][::-1]):
            if classes[h] == CLASSES.index("H"):
                out["q_alkyl_H_from_C"][[h, c]] += (1.0, -1.0)
    return out


# -- Lennard-Jones: one pass over the pairs gives every derivative -----------------------------------------------------


def class_sums(top, classes: np.ndarray, x: np.ndarray, cell: np.ndarray | None) -> np.ndarray:
    """(2, 5, 5): sums of r^-12 and r^-6 over the pairs of atom classes a <= b, as the engine weights them.

    With geometric mixing the LJ energy of a pair is A_i A_j r^-12 - B_i B_j r^-6, A = 2 sqrt(eps) sigma^6 and
    B = 2 sqrt(eps) sigma^3. So these sums hold everything the energy needs for any eps and sigma. Pairs inside the
    cutoff count 1, 1-4 pairs count scale_14_lj at any distance, and the tail correction is added as its integral.
    """
    n, n_mol = top.n_atoms, len(classes)
    if cell is None:
        i, j = np.triu_indices(n, 1)
        d = x[i] - x[j]
    else:
        from scipy.spatial import cKDTree

        edge = np.diag(cell)
        if not np.allclose(cell, np.diag(edge)):
            raise SystemExit("orthorhombic boxes only")
        tree = cKDTree(np.mod(x, edge) % edge, boxsize=edge)
        i, j = tree.query_pairs(CUTOFF_NM, output_type="ndarray").T
        d = x[i] - x[j]
        d -= edge * np.rint(d / edge)
    skip = np.zeros((n_mol, n_mol), dtype=bool)  # 1-2, 1-3 and 1-4 pairs of the template; canonical atom order
    for a, b in (*top.excluded, *top.pairs14):
        if b < n_mol:
            skip[a, b] = skip[b, a] = True
    keep = ~((i // n_mol == j // n_mol) & skip[i % n_mol, j % n_mol])
    weight = np.ones(int(keep.sum()))
    a14 = np.array(top.pairs14)
    d14 = x[a14[:, 0]] - x[a14[:, 1]]
    if cell is not None:
        d14 -= edge * np.rint(d14 / edge)
    d, i, j = np.vstack([d[keep], d14]), np.append(i[keep], a14[:, 0]), np.append(j[keep], a14[:, 1])
    weight = np.append(weight, np.full(len(a14), top.scale_14_lj))
    inv6 = np.einsum("ij,ij->i", d, d) ** -3.0
    ci, cj = classes[i % n_mol], classes[j % n_mol]
    pair = np.minimum(ci, cj) * len(CLASSES) + np.maximum(ci, cj)
    k = len(CLASSES)
    sums = np.array([np.bincount(pair, weight * w, k * k).reshape(k, k) for w in (inv6 * inv6, inv6)])
    if cell is not None:
        count = np.bincount(classes, minlength=k) * (n // n_mol)
        pairs = np.triu(np.outer(count, count) * (2.0 - np.eye(k)))  # ordered pairs of classes, folded to a <= b
        shell = 2.0 * math.pi / float(np.prod(edge))
        sums += np.array([pairs * shell / (9 * CUTOFF_NM**9), pairs * shell / (3 * CUTOFF_NM**3)])
    return sums


def lj_energy(sums: np.ndarray, eps: np.ndarray, sigma: np.ndarray) -> float:
    a, b = 2 * np.sqrt(eps) * sigma**6, 2 * np.sqrt(eps) * sigma**3
    return float(np.sum(np.outer(a, a) * sums[0] - np.outer(b, b) * sums[1]))


def lj_derivatives(sums: np.ndarray, eps: np.ndarray, sigma: np.ndarray) -> np.ndarray:
    """dU/dln eps and dU/dln sigma of the five classes (kJ/mol)."""
    a, b = 2 * np.sqrt(eps) * sigma**6, 2 * np.sqrt(eps) * sigma**3
    rep, att = np.outer(a, a) * sums[0], np.outer(b, b) * sums[1]
    both = np.array([rep.sum(0) + rep.sum(1), att.sum(0) + att.sum(1)])  # a pair a-a counts twice, as it must
    return np.concatenate([0.5 * (both[0] - both[1]), 6 * both[0] - 3 * both[1]])


# -- Coulomb: exact differences of a quadratic form --------------------------------------------------------------------


class Coulomb:
    """Coulomb energy (kJ/mol) for the package's charges and for charges shifted by +-DQ along each transfer."""

    def __init__(self, oracle, top, directions: dict[str, np.ndarray], platform: str) -> None:
        import openmm as mm

        self.contexts = []
        copies = top.n_atoms // len(next(iter(directions.values())))
        for shift in [0.0, *(s * np.tile(d, copies) for d in directions.values() for s in (DQ, -DQ))]:
            system = oracle.molecular_system(
                dataclasses.replace(top, charges_e=top.charges_e + shift),
                cutoff_nm=None if top.cell_nm is None else CUTOFF_NM, ewald_tolerance=EWALD_TOLERANCE)  # fmt: skip
            for k in reversed(range(system.getNumForces())):
                if oracle.TERMS[system.getForce(k).getForceGroup()] != "coulomb":
                    system.removeForce(k)
            self.contexts.append(
                mm.Context(system, mm.VerletIntegrator(0.001), mm.Platform.getPlatformByName(platform))
            )

    def __call__(self, x: np.ndarray, cell: np.ndarray | None) -> tuple[float, np.ndarray]:
        """The energy, and dU/dtheta of the four charge knobs."""
        import openmm as mm
        from openmm import unit

        e = []
        for context in self.contexts:
            if cell is not None:
                context.setPeriodicBoxVectors(*(mm.Vec3(*row) for row in cell))
            context.setPositions(x)
            e.append(context.getState(getEnergy=True).getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole))
        plus, minus = np.array(e[1::2]), np.array(e[2::2])
        return e[0], np.append(2 * e[0], (plus - minus) / (2 * DQ))


def derivatives(oracle, package: Path, frames: dict[str, np.ndarray], platform: str) -> dict[str, np.ndarray]:
    """dU/dtheta (frames x 14), and the LJ and Coulomb energies, of one run."""
    molecule, top = load(oracle, package)
    classes = atom_classes(molecule)
    eps, sigma = (class_values(v, classes) for v in (top.epsilon_kjmol, top.sigma_nm))
    if top.combination_rule != "geometric" or top.pairs is not None:
        raise SystemExit(f"{package}: needs geometric mixing without pair overrides")
    coulomb = Coulomb(oracle, top, charge_directions(molecule, classes), platform)
    cells = frames["cell_nm"] if top.cell_nm is not None else [None] * len(frames["x_nm"])
    du, lj, coul = [], [], []
    for x, cell in zip(frames["x_nm"], cells, strict=True):
        sums = class_sums(top, classes, x, cell)
        e, dq = coulomb(x, cell)
        lj.append(lj_energy(sums, eps, sigma))
        coul.append(e)
        du.append(np.concatenate([lj_derivatives(sums, eps, sigma), dq]))
    return {"du": np.array(du), "lj": np.array(lj), "coulomb": np.array(coul)}


def load(oracle, package: Path) -> tuple[dict, object]:
    """The one molecule type of a package, and the package expanded by the oracle."""
    doc = json.loads((package / "system.json").read_text(encoding="utf-8"))
    (name,) = {c["molecule_type"] for c in doc["components"]}
    return doc["molecule_types"][name], oracle.load_topology(package)


def class_values(per_atom: np.ndarray, classes: np.ndarray) -> np.ndarray:
    """The LJ parameter of each class; refuses a class whose atoms differ."""
    first = per_atom[: len(classes)]
    if not np.array_equal(per_atom, np.tile(first, len(per_atom) // len(classes))):
        raise SystemExit("the molecules of the package differ")
    values = [set(first[classes == k].tolist()) for k in range(len(CLASSES))]
    if any(len(v) != 1 for v in values):
        raise SystemExit(f"an atom class has no single LJ value: {values}")
    return np.array([v.pop() for v in values])


# -- slopes ------------------------------------------------------------------------------------------------------------


def liquid_slopes(v: np.ndarray, u: np.ndarray, du: np.ndarray, beta: float) -> tuple[np.ndarray, np.ndarray]:
    """dln rho/dtheta, and d<U>/dtheta of the box, at constant pressure."""

    def cov(a: np.ndarray) -> np.ndarray:
        return (a[:, None] * du).mean(0) - a.mean() * du.mean(0)

    return beta * cov(v) / v.mean(), du.mean(0) - beta * cov(u)


def with_sums(du: np.ndarray) -> np.ndarray:
    """The 14 knobs and, behind them, all eps together and all sigma together."""
    k = len(CLASSES)
    return np.column_stack([du, du[:, :k].sum(1), du[:, k : 2 * k].sum(1)])


def jackknife(blocks: np.ndarray, estimate) -> tuple[np.ndarray, np.ndarray]:
    """The estimate from all frames, and its covariance from leaving out one block at a time."""
    full = estimate(np.ones(len(blocks), dtype=bool))
    left = np.array([estimate(blocks != b) for b in np.unique(blocks)])
    dev = left - left.mean(0)
    return full, (len(left) - 1) / len(left) * dev.T @ dev


def slopes(liquid: dict, gas: list[dict], molecules: int, dh_vap: float, beta: float) -> dict[str, dict]:
    """dln rho/dtheta and dln dH_vap/dtheta with errors; theta is ln eps, ln sigma, ln(charge factor) or e."""
    names = (*KNOBS, "all_eps", "all_sigma")
    m = len(names)
    v, u, du = liquid["volume_nm3"], liquid["potential_kjmol"], with_sums(liquid["du"])

    def of_liquid(keep):
        rho, energy = liquid_slopes(v[keep], u[keep], du[keep], beta)
        return np.concatenate([rho, -energy / molecules / dh_vap])

    ug, dug = np.concatenate([g["potential_kjmol"] for g in gas]), with_sums(np.concatenate([g["du"] for g in gas]))
    value, cov = jackknife(block_index(len(v), LIQUID_BLOCKS), of_liquid)
    gas_blocks = np.concatenate([block_index(len(g["du"]), GAS_BLOCKS_PER_SEED) + k * GAS_BLOCKS_PER_SEED
                                 for k, g in enumerate(gas)])  # fmt: skip
    ones = np.ones(len(ug))
    value_gas, cov_gas = jackknife(gas_blocks, lambda keep: liquid_slopes(ones[keep], ug[keep], dug[keep], beta)[1])
    value[m:] += value_gas / dh_vap
    cov[m:, m:] += cov_gas / dh_vap**2
    r = [float(np.corrcoef(v, du[:, k])[0, 1]) for k in range(m)]
    return {
        name: {
            "dln_rho": {"value": float(value[k]), "se": math.sqrt(cov[k, k])},
            "dln_dh_vap": {"value": float(value[m + k]), "se": math.sqrt(cov[m + k, m + k])},
            "covariance": float(cov[k, m + k]),
            "correlation_V_dU": r[k],
        }
        for k, name in enumerate(names)
    }


def block_index(n: int, blocks: int) -> np.ndarray:
    return np.arange(n) * blocks // n


# -- steps -------------------------------------------------------------------------------------------------------------


def runs() -> list[tuple[str, str, Path, Path]]:
    """(name, phase, run folder, package): SC-7's three liquids, and this study's nine gas runs."""
    out = [(f"emc_{t}", "liquid", run_folder(LIQUID, f"emc_{t}"),
            STUDIES / LIQUID / "packages" / f"emc_{t}.ucsys") for t in TAGS]  # fmt: skip
    for t in TAGS:
        for s in SEEDS:
            name = f"gas_{t}_s{s}"
            out.append((name, "gas", run_folder(HERE.name, name), STUDIES / GAS_PACKAGES / f"{name}.ucsys"))
    return out


def run_folder(study: str, system: str) -> Path:
    """The run in the studies folder, else in the run folder on the Linux disk."""
    tried = [root / study / "runs" / system / "T25C" for root in (STUDIES, RUNS)]
    return next((p for p in tried if (p / "out/trajectory.h5").is_file()), tried[0])


def input_files(run: Path, package: Path) -> list[Path]:
    return [run / "out/trajectory.h5", run / "out/thermo.tsv", package / "system.json", package / "positions.npy"]


def sha256(path: Path) -> str:
    with path.open("rb") as fh:
        return hashlib.file_digest(fh, "sha256").hexdigest()


def head_commit() -> str | None:
    """HEAD of the checkout. Not whether it is clean: a study moved to the Linux disk always looks modified to git."""
    out = subprocess.run(["git", "-C", str(ROOT), "rev-parse", "HEAD"], capture_output=True, text=True, check=False)
    return out.stdout.strip() if out.returncode == 0 else None


def read_thermo(path: Path, steps: np.ndarray) -> dict[str, np.ndarray]:
    """Potential energy and volume at the given steps; a restarted run may repeat rows, and the last one wins."""
    rows = {}
    with path.open() as fh:
        names = fh.readline().lstrip("# ").strip().split("\t")
        wanted = set(steps.tolist())
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if int(f[0]) in wanted:
                rows[int(f[0])] = f
    if missing := wanted - rows.keys():
        raise SystemExit(f"{path}: no row for steps {sorted(missing)[:3]}")
    columns = ["potential_kjmol"] + ["volume_nm3"] * ("volume_nm3" in names)
    return {c: np.array([float(rows[s][names.index(c)] or "nan") for s in steps.tolist()]) for c in columns}


def extract(work: Path) -> None:
    import h5py

    work.mkdir(parents=True, exist_ok=True)
    for name, phase, run, package in runs():
        with h5py.File(run / "out/trajectory.h5", "r") as fh:
            p = fh["particles/all/position"]
            keep = np.flatnonzero(p["time"][()] > SKIP_PS + 1e-3)
            if len(keep) != FRAMES[phase]:
                raise SystemExit(f"{name}: {len(keep)} frames after {SKIP_PS} ps, expected {FRAMES[phase]}")
            data = {"x_nm": np.asarray(p["value"][keep], dtype=np.float64), "step": p["step"][keep]}
            if phase == "liquid":
                data["cell_nm"] = np.asarray(fh["particles/all/box/edges/value"][keep], dtype=np.float64)
        data |= read_thermo(run / "out/thermo.tsv", data["step"])
        hashes = json.dumps({f.name: sha256(f) for f in input_files(run, package)})
        np.savez(work / f"{name}.npz", inputs=hashes, **data)
        print(f"{name}: {len(keep)} frames", flush=True)


def energies(work: Path) -> None:
    sys.path.insert(0, str(ROOT / "tools/oracle"))
    import openmm
    import oracle

    failed = []
    for name, phase, _, package in runs():
        start = time.monotonic()
        frames = dict(np.load(work / f"{name}.npz"))
        out = derivatives(oracle, package, frames, "CPU" if phase == "liquid" else "Reference")
        check = energy_check(oracle, package, frames, out)
        if not check <= ENERGY_CHECK:
            failed.append(f"{name}: the energy differs from the run's by {check:.3f} SD")
        np.savez(work / f"{name}.du.npz", energy_check=check, openmm=openmm.__version__, **out)
        print(f"{name}: {time.monotonic() - start:.0f} s, energy within {check:.1e} SD of the run's", flush=True)
    if failed:
        raise SystemExit("checks failed:\n  " + "\n  ".join(failed))


def energy_check(oracle, package: Path, frames: dict, out: dict) -> float:
    """Largest |U(recomputed) - U(thermo)| of the first and the last frame, in SDs of U over the run."""
    _, top = load(oracle, package)
    system = oracle.molecular_system(top, cutoff_nm=None if top.cell_nm is None else CUTOFF_NM)
    worst = 0.0
    for k in (0, -1):
        cell = frames["cell_nm"][k] if "cell_nm" in frames else None
        terms = oracle.energy_terms(system, frames["x_nm"][k], cell)
        total = out["lj"][k] + out["coulomb"][k] + sum(terms[t] for t in ("bond", "angle", "dihedral", "improper"))
        worst = max(worst, abs(total - frames["potential_kjmol"][k]))
    return float(worst / np.std(frames["potential_kjmol"]))


def report(work: Path, out: Path) -> None:
    import ucmd_analysis
    from ucmd_analysis.constants import GAS_CONSTANT_KJ_PER_MOL_K

    points = json.loads(MAP.read_text())["points"]
    beta = 1.0 / (GAS_CONSTANT_KJ_PER_MOL_K * T_K)
    data = {n: {**np.load(work / f"{n}.npz"), **np.load(work / f"{n}.du.npz")} for n, *_ in runs()}
    if bad := [n for n, d in data.items() if not d["energy_check"] <= ENERGY_CHECK]:
        raise SystemExit(f"the energy check failed for {bad}: no result")
    package = STUDIES / LIQUID / "packages/emc_e100.ucsys/system.json"
    molecules = sum(c["count"] for c in json.loads(package.read_text())["components"])
    result = {
        "study": HERE.name, "model": "M1", "system": "neat EMC", "T_K": T_K, "molecules": molecules,
        "units": "slope per unit of ln eps, ln sigma, ln(charge factor), or per e transferred",
        "estimator": {"skip_ps": SKIP_PS, "frames": FRAMES, "liquid_blocks": LIQUID_BLOCKS,
                      "gas_blocks_per_seed": GAS_BLOCKS_PER_SEED, "error": "delete-one-block jackknife"},
        "provenance": {"umbrella_commit": head_commit(), "script_sha256": sha256(Path(__file__)),
                       "ucmd_analysis_version": ucmd_analysis.__version__,
                       "openmm_version": sorted({str(d["openmm"]) for d in data.values()}),
                       "inputs_sha256": {n: json.loads(str(d["inputs"])) for n, d in data.items()}},
        "energy_check_sd": {n: float(d["energy_check"]) for n, d in data.items()},
        "points": {t: {"s_eps": points[t]["s_eps"], "dh_vap_kjmol": points[t]["dh_vap_kjmol"],
                       "slopes": slopes(data[f"emc_{t}"], [data[f"gas_{t}_s{s}"] for s in SEEDS], molecules,
                                        points[t]["dh_vap_kjmol"], beta)} for t in TAGS},
    }  # fmt: skip
    text = json.dumps(result, indent=1, allow_nan=False) + "\n"
    out.parent.mkdir(parents=True, exist_ok=True)
    with out.open("x") as fh:  # never over an existing result
        fh.write(text)
    for t in TAGS:
        for knob, s in result["points"][t]["slopes"].items():
            pair = "  ".join(f"{k} {s[k]['value']:+.3f} +- {s[k]['se']:.3f}" for k in ("dln_rho", "dln_dh_vap"))
            print(f"{t} {knob:28s} {pair}")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("step", choices=("inputs", "extract", "energies", "slopes"))
    parser.add_argument("--phase", choices=("all", "liquids"), default="all", help="for inputs")
    parser.add_argument("--work", type=Path)
    parser.add_argument("--out", type=Path, default=HERE / "result/gradient.json")
    args = parser.parse_args()
    if args.step == "inputs":
        wanted = ("liquid",) if args.phase == "liquids" else ("liquid", "gas")
        files = [f for _, phase, run, package in runs() if phase in wanted for f in input_files(run, package)]
        if missing := [str(f) for f in files if not f.is_file()]:
            print("missing:", *missing, sep="\n  ", file=sys.stderr)
            raise SystemExit(2)
        print(*files, sep="\n")
    elif args.step == "slopes":
        report(args.work, args.out)
    else:
        {"extract": extract, "energies": energies}[args.step](args.work)


if __name__ == "__main__":
    main()
