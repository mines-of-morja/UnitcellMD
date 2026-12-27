"""Tests of gradient.py against independent references: the oracle with changed parameters, and exact reweighting.

    tools/oracle/.venv/bin/python -m pytest studies/2026-12-27_i2a-emc-gradient     # needs OpenMM; the full chain is
                                                                                    # skipped without h5py
"""

import importlib.util
import json
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

HERE = Path(__file__).absolute().parent  # not resolve(): the folder may be a link to the Linux disk
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "tools/oracle"))
oracle = pytest.importorskip("oracle")

spec = importlib.util.spec_from_file_location("gradient", HERE / "gradient.py")
g = importlib.util.module_from_spec(spec)
spec.loader.exec_module(g)

EMC = ROOT / "tools/oracle/reference/molecules/EMC"
SIDE, SPACING = 3, 0.95  # nm; 27 EMC in 2.85 nm, just above twice the cutoff
BETA = 0.4034  # 1/(kJ/mol), near 298 K; any value will do here
# The atoms of LigParGen's EMC by name, written out here so that the classes are not taken from the code under test.
NAMES = {
    "carbonyl_C": ["C00"], "carbonyl_O": ["O02"], "ester_O": ["O01", "O03"], "alkyl_C": ["C04", "C05", "C06"],
    "H": ["H07", "H08", "H09", "H0A", "H0B", "H0C", "H0D", "H0E"],
}  # fmt: skip
MOVES = {
    "q_carbonyl_C_from_O": {"C00": 1, "O02": -1},
    "q_carbonyl_C_from_ester_O": {"C00": 1, "O01": -0.5, "O03": -0.5},
    "q_alkyl_H_from_C": {**dict.fromkeys(NAMES["H"], 1), "C04": -3, "C05": -2, "C06": -3},
}


def package(folder: Path, side: int, spacing: float | None, seed: int = 1, change=None) -> Path:
    """side^3 EMC on a lattice with small random shifts (spacing None: one molecule, no box); `change` edits the doc."""
    doc = json.loads((EMC / "system.json").read_text())
    x = np.load(EMC / "positions.npy")
    x = x - x.mean(0)
    (name,) = doc["molecule_types"]
    if spacing is not None:
        rng = np.random.default_rng(seed)
        cells = np.array(np.meshgrid(*[np.arange(side)] * 3)).reshape(3, -1).T * spacing
        x = np.vstack([x + c + 0.02 * rng.standard_normal(3) for c in cells])
        doc |= {"cell_nm": (np.eye(3) * side * spacing).tolist(), "periodicity": [True] * 3}
        doc |= {"components": [{"molecule_type": name, "count": side**3}], "atom_count": len(x)}
    if change is not None:
        change(doc)
    folder.mkdir(parents=True)
    (folder / "system.json").write_text(json.dumps(doc))
    np.save(folder / "positions.npy", x)
    return folder


def shifted(knob: str, h: float):
    """The package edit that moves one parameter by h, through atom names only."""

    def change(doc: dict) -> None:
        (molecule,) = doc["molecule_types"].values()
        for atom in molecule["atoms"]:
            if knob == "charge_scale":
                atom["charge_e"] *= np.exp(h)
            elif knob in MOVES:
                atom["charge_e"] += h * MOVES[knob].get(atom["name"], 0)
            else:
                kind, cls = knob.split("_", 1)
                if atom["name"] in NAMES[cls]:
                    key = {"eps": "epsilon_kjmol", "sigma": "sigma_nm"}[kind]
                    doc["forcefield"]["atom_types"][atom["type"]][key] *= np.exp(h)

    return change


def oracle_energy(pkg: Path) -> float:
    """LJ (truncated, with tail), 1-4 LJ and Coulomb, from the oracle alone."""
    top = oracle.load_topology(pkg)
    periodic = top.cell_nm is not None
    system = oracle.molecular_system(top, cutoff_nm=1.4 if periodic else None, ewald_tolerance=1e-5)
    terms = oracle.energy_terms(system, top.positions_nm, top.cell_nm)
    tail = oracle.lj_dispersion_correction_types(top, 1.4) if periodic else 0.0
    return terms["lj"] + terms["lj14"] + terms["coulomb"] + tail


def frames_of(pkg: Path) -> dict:
    top = oracle.load_topology(pkg)
    out = {"x_nm": top.positions_nm[None]}
    return out if top.cell_nm is None else out | {"cell_nm": top.cell_nm[None]}


def test_classes_and_transfers_by_name():
    molecule, _ = g.load(oracle, EMC)
    names = [a["name"] for a in molecule["atoms"]]
    classes = g.atom_classes(molecule)
    for k, c in enumerate(g.CLASSES):
        assert [names[i] for i in np.flatnonzero(classes == k)] == NAMES[c]
    for knob, dq in g.charge_directions(molecule, classes).items():
        assert dict(zip(names, dq, strict=True)) == {n: MOVES[knob].get(n, 0) for n in names}
        assert abs(dq.sum()) < 1e-12


@pytest.mark.parametrize("spacing", [None, SPACING])
def test_energy_against_the_oracle(tmp_path, spacing):
    pkg = package(tmp_path / "p", SIDE, spacing)
    out = g.derivatives(oracle, pkg, frames_of(pkg), "Reference")
    assert out["lj"][0] + out["coulomb"][0] == pytest.approx(oracle_energy(pkg), rel=1e-7)


@pytest.mark.parametrize("knob", g.KNOBS)
@pytest.mark.parametrize("spacing", [None, SPACING])
def test_derivative_against_the_oracle(tmp_path, spacing, knob):
    pkg, h = package(tmp_path / "p", SIDE, spacing), 1e-3
    du = g.derivatives(oracle, pkg, frames_of(pkg), "Reference")["du"][0, g.KNOBS.index(knob)]
    up, down = (oracle_energy(package(tmp_path / f"{s}", SIDE, spacing, change=shifted(knob, s * h))) for s in (1, -1))
    assert du == pytest.approx((up - down) / (2 * h), rel=2e-4, abs=2e-3)


def test_single_precision_platform_is_good_enough(tmp_path):
    pkg = package(tmp_path / "p", SIDE, SPACING)
    a, b = (g.derivatives(oracle, pkg, frames_of(pkg), p)["du"][0] for p in ("Reference", "CPU"))
    assert np.abs(a - b).max() < 0.5  # kJ/mol for the box; du fluctuates by far more


def made_up_frames(n: int, seed: int, periodic: bool) -> dict:
    """Correlated V, U and dU/dtheta; the numbers have no meaning."""
    rng = np.random.default_rng(seed)
    z = rng.standard_normal((n, 4))
    du = 3 * z @ rng.standard_normal((4, len(g.KNOBS))) + rng.standard_normal((n, len(g.KNOBS))) - 50
    return {"potential_kjmol": -400 + 8 * z[:, 0] + 3 * z[:, 1], "du": du,
            "volume_nm3": 83 + 0.6 * z[:, 1] - 0.3 * z[:, 2] if periodic else np.full(n, np.nan)}  # fmt: skip


def test_slopes_are_the_derivative_of_exact_reweighting():
    """<A>(theta) = sum A w / sum w with w = exp(-beta theta dU): no fluctuation formula, no sign to copy."""
    liquid, gas = made_up_frames(60, 1, True), [made_up_frames(40, s, False) for s in (2, 3, 4)]
    molecules, dh = 7, 54.0
    got = g.slopes(liquid, gas, molecules, dh, BETA)
    ug, dug = (np.concatenate([f[k] for f in gas]) for k in ("potential_kjmol", "du"))

    def at(k: int, h: float) -> tuple[float, float]:
        w = np.exp(-BETA * h * liquid["du"][:, k])
        wg = np.exp(-BETA * h * dug[:, k])
        ln_rho = -np.log(np.average(liquid["volume_nm3"], weights=w))
        u_liquid = np.average(liquid["potential_kjmol"] + h * liquid["du"][:, k], weights=w)
        return ln_rho, (np.average(ug + h * dug[:, k], weights=wg) - u_liquid / molecules) / dh

    h = 1e-5
    for k, knob in enumerate(g.KNOBS):
        rho, vap = ((a - b) / (2 * h) for a, b in zip(at(k, h), at(k, -h), strict=True))
        assert got[knob]["dln_rho"]["value"] == pytest.approx(rho, rel=1e-5), knob
        assert got[knob]["dln_dh_vap"]["value"] == pytest.approx(vap, rel=1e-5), knob
    for total, kind in (("all_eps", "eps_"), ("all_sigma", "sigma_")):
        for q in ("dln_rho", "dln_dh_vap"):
            parts = sum(got[f"{kind}{c}"][q]["value"] for c in g.CLASSES)
            assert got[total][q]["value"] == pytest.approx(parts, rel=1e-10)


def test_jackknife_of_a_mean_and_blocks():
    x = np.random.default_rng(5).standard_normal((40, 2))
    value, cov = g.jackknife(np.arange(40), lambda keep: x[keep].mean(0))
    assert value == pytest.approx(x.mean(0))
    assert cov == pytest.approx(np.cov(x.T) / 40)
    assert np.bincount(g.block_index(150, 10)).tolist() == [15] * 10


def test_error_bars_cover_a_known_slope():
    """Gaussian V, U, dU with a chosen covariance: the true slope is +beta cov(V, dU)/V. 400 cases of 150 frames."""
    rng, hits, true = np.random.default_rng(6), 0, 0.4034 * 0.6 * 5.0 * 0.5 / 83
    for _ in range(400):
        a, b = rng.standard_normal((2, 150))
        liquid = {"volume_nm3": 83 + 0.6 * a, "potential_kjmol": b,
                  "du": np.tile((5.0 * (0.5 * a + 0.75**0.5 * b))[:, None], len(g.KNOBS))}  # fmt: skip
        gas = [{"potential_kjmol": b[:50], "du": np.zeros((50, len(g.KNOBS)))}] * 3
        s = g.slopes(liquid, gas, 1, 1.0, 0.4034)["eps_H"]["dln_rho"]
        hits += abs(s["value"] - true) < s["se"]
    assert 0.60 < hits / 400 < 0.74  # 0.657 expected for 9 degrees of freedom


def test_errors_and_covariance_match_the_scatter_over_repeats():
    """300 repeats: the mean reported variances and covariance equal those of the values. Gas and liquid matter alike."""
    rng, knobs = np.random.default_rng(8), len(g.KNOBS)
    values, reported = [], []
    for _ in range(300):
        a, b, c = rng.standard_normal((3, 100))
        x, y = rng.standard_normal((2, 90))
        liquid = {"volume_nm3": 83 + 0.6 * a, "potential_kjmol": 5 * a + 3 * b,
                  "du": np.tile((4 * a + 2 * c)[:, None], knobs)}  # fmt: skip
        gas = [{"potential_kjmol": 12 * x[k::3], "du": np.tile((3 * y)[k::3, None], knobs)} for k in range(3)]
        s = g.slopes(liquid, gas, 1, 50.0, BETA)["eps_H"]
        values.append([s[q]["value"] for q in ("dln_rho", "dln_dh_vap")])
        reported.append([s["dln_rho"]["se"] ** 2, s["dln_dh_vap"]["se"] ** 2, s["covariance"]])
    scatter = np.cov(np.array(values).T)
    assert np.mean(reported, 0) == pytest.approx([scatter[0, 0], scatter[1, 1], scatter[0, 1]], rel=0.25)
    assert abs(scatter[0, 1]) > 0.3 * (scatter[0, 0] * scatter[1, 1]) ** 0.5  # a covariance worth testing


SMALL = {"liquid": 20, "gas": 10}


@pytest.fixture(scope="module")
def made_up_runs(tmp_path_factory):
    """SC-7's folders with small made-up runs, whose thermo rows are the oracle's energies of the stored frames."""
    h5py = pytest.importorskip("h5py")
    pytest.importorskip("ucmd_analysis")
    root = tmp_path_factory.mktemp("made-up")
    with pytest.MonkeyPatch.context() as m:
        m.setattr(g, "STUDIES", root)
        m.setattr(g, "RUNS", root / "none")
        write_runs(h5py)
    return root


@pytest.fixture
def workspace(made_up_runs, tmp_path, monkeypatch):
    shutil.copytree(made_up_runs, tmp_path / "studies")
    monkeypatch.setattr(g, "STUDIES", tmp_path / "studies")
    monkeypatch.setattr(g, "RUNS", tmp_path / "none")
    monkeypatch.setattr(g, "FRAMES", dict(SMALL))
    return tmp_path


def write_runs(h5py) -> None:
    rng = np.random.default_rng(7)
    for name, phase, run, pkg in g.runs():
        package(pkg, SIDE, SPACING if phase == "liquid" else None)
        top = oracle.load_topology(pkg)
        n = SMALL[phase]
        steps = np.arange(n + 51) * 10000
        scale = 1 + 0.004 * rng.standard_normal(len(steps)) if phase == "liquid" else np.ones(len(steps))
        x = top.positions_nm * scale[:, None, None] + 0.001 * rng.standard_normal((len(steps), top.n_atoms, 3))
        (run / "out").mkdir(parents=True)
        system = oracle.molecular_system(top, cutoff_nm=1.4 if phase == "liquid" else None, ewald_tolerance=1e-5)
        with h5py.File(run / "out/trajectory.h5", "w") as fh:
            p = fh.create_group("particles/all/position")
            p["value"], p["step"], p["time"] = x.astype(np.float32), steps, steps * 1e-3
            if phase == "liquid":
                fh["particles/all/box/edges/value"] = top.cell_nm * scale[:, None, None]
        head = ["# step", "time_ps", "potential_kjmol"] + ["volume_nm3"] * (phase == "liquid")
        with (run / "out/thermo.tsv").open("w") as fh:
            print(*head, sep="\t", file=fh)
            for k in range(51, len(steps)):
                row = [steps[k], steps[k] * 1e-3]
                cell = None if phase == "gas" else top.cell_nm * scale[k]
                e = oracle.energy_terms(system, x[k].astype(np.float32), cell)["total"]
                if phase == "liquid":
                    e += oracle.lj_dispersion_correction_types(top, 1.4) / scale[k] ** 3
                    row += [e, np.linalg.det(cell)]
                else:
                    row += [e]
                print(*row, sep="\t", file=fh)


def test_the_whole_chain(workspace):
    work, out = workspace / "work", workspace / "gradient.json"
    g.extract(work)
    g.energies(work)
    g.report(work, out)
    result = json.loads(out.read_text())
    assert list(result["points"]) == list(g.TAGS)
    assert set(result["points"]["e100"]["slopes"]) == {*g.KNOBS, "all_eps", "all_sigma"}
    assert max(result["energy_check_sd"].values()) < g.ENERGY_CHECK
    origin = result["provenance"]
    assert origin["script_sha256"] == g.sha256(HERE / "gradient.py")
    assert set(origin["inputs_sha256"]) == {n for n, *_ in g.runs()}
    run, package_ = next((r, p) for n, _, r, p in g.runs() if n == "gas_e085_s2")
    files = {f.name: g.sha256(f) for f in g.input_files(run, package_)}
    assert origin["inputs_sha256"]["gas_e085_s2"] == files and len(files) == 4
    with pytest.raises(FileExistsError):
        g.report(work, out)


def test_wrong_energies_stop_the_chain(workspace):
    run = next(r for n, _, r, _ in g.runs() if n == "emc_e085")
    lines = (run / "out/thermo.tsv").read_text().splitlines()
    steps = [r.split("\t", 1)[0] for r in lines[1:]]
    rest = [r.split("\t", 1)[1] for r in lines[1:]]
    rest = rest[1:] + rest[:1]  # every row holds the energy of the next frame
    (run / "out/thermo.tsv").write_text("\n".join([lines[0], *map("\t".join, zip(steps, rest, strict=True))]) + "\n")
    g.extract(workspace / "work")
    with pytest.raises(SystemExit, match="emc_e085"):
        g.energies(workspace / "work")
    with pytest.raises(SystemExit, match="energy check failed"):
        g.report(workspace / "work", workspace / "out.json")


def test_missing_frames_stop_the_chain(workspace, monkeypatch):
    monkeypatch.setitem(g.FRAMES, "liquid", 21)
    with pytest.raises(SystemExit, match="20 frames after 500.0 ps, expected 21"):
        g.extract(workspace / "work")


STUB = """#!/usr/bin/env bash
echo "$(basename "$(dirname "$(dirname "$(dirname "$0")")")") $2 $3 $4 threads=$OPENMM_CPU_THREADS" >> "$LOG"
[ "$2" != inputs ] || echo "$READABLE"
"""


@pytest.mark.parametrize("phase", ["all", "liquids"])
def test_the_job_finds_its_tools_when_the_study_is_a_link(tmp_path, phase):
    """tools/study/runs_on_ext4.sh moves the study to another disk and leaves a link; `..` must not follow it there."""
    disk, workspace = tmp_path / "disk" / HERE.name, tmp_path / "workspace"
    disk.mkdir(parents=True)
    shutil.copy(HERE / "run.sh", disk)
    (workspace / "studies").mkdir(parents=True)
    (workspace / "studies" / HERE.name).symlink_to(disk)
    for venv in ("ucmd-analysis/.venv", "tools/oracle/.venv"):
        python = workspace / venv / "bin/python"
        python.parent.mkdir(parents=True)
        python.write_text(STUB)
        python.chmod(0o755)
    log, readable = tmp_path / "log", tmp_path / "input"
    readable.write_text("x")
    env = {"PATH": "/usr/bin:/bin", "HOME": str(tmp_path), "LOG": str(log), "READABLE": str(readable)}
    command = ["bash", f"studies/{HERE.name}/run.sh", *(["liquids"] if phase == "liquids" else [])]
    done = subprocess.run(command, cwd=workspace, env=env, capture_output=True, text=True, check=False)
    assert done.returncode == 0, done.stderr
    calls = [line.split()[:2] for line in log.read_text().splitlines()]
    steps = [["ucmd-analysis", "extract"], ["oracle", "energies"], ["ucmd-analysis", "slopes"]]
    assert calls == [["ucmd-analysis", "inputs"], *(steps if phase == "all" else [])]
    assert f"--phase {phase} threads=4" in log.read_text()
