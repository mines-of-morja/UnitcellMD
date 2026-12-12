"""Every valid fixture passes; every invalid fixture fails with exactly its expected code."""

import copy
import json
import os
import shutil
from pathlib import Path

import pytest
from conftest import FIXTURES, load_system

from ucmd_spec.run_config import validate_run_config
from ucmd_spec.system import validate_system_package

VALID = sorted(p for p in (FIXTURES / "valid").iterdir() if p.is_dir())
INVALID = sorted(p for p in (FIXTURES / "invalid").iterdir() if p.is_dir())
RUNS = sorted((FIXTURES / "runs").glob("*.toml"))
INVALID_RUNS = json.loads((FIXTURES / "runs" / "invalid" / "expected.json").read_text())


def test_fixture_sets_are_complete() -> None:
    assert {p.name for p in VALID} == {
        "argon-864",
        "drude-li-water",
        "harmonic-3d",
        "kob-andersen-500",
        "nacl-crystal",
        "water-2",
    }
    assert len(INVALID) >= 21
    assert len(RUNS) >= 2 and len(INVALID_RUNS) >= 5


@pytest.mark.parametrize("package", VALID, ids=lambda p: p.name)
def test_valid_package_passes(package) -> None:
    report = validate_system_package(package)
    assert report.ok, report.error
    assert not report.issues


@pytest.mark.parametrize("package", INVALID, ids=lambda p: p.name)
def test_invalid_package_reports_its_code(package) -> None:
    expected = json.loads((package / "expected.json").read_text())["code"]
    report = validate_system_package(package)
    assert report.error is not None, f"{package.name} unexpectedly valid"
    assert report.error.code == expected, report.error


def test_every_error_code_of_the_spec_has_a_fixture() -> None:
    codes = {json.loads((p / "expected.json").read_text())["code"] for p in INVALID}
    assert codes == {
        "E_JSON",
        "E_FORMAT",
        "E_VERSION",
        "E_UNITS",
        "E_SCHEMA",
        "E_REFERENCE",
        "E_PAIR_OVERRIDE",
        "E_SPECIES_SCALE",
        "E_INDEX",
        "E_ATOM_COUNT",
        "E_CELL",
        "E_ARRAY_MISSING",
        "E_ARRAY_FORMAT",
        "E_NONFINITE",
        "E_PARAMETERS",
        "E_DRUDE",
        "E_NET_CHARGE",
        "E_MOLECULE_SPLIT",
    }


@pytest.mark.parametrize("run", RUNS, ids=lambda p: p.name)
def test_valid_run_config_passes_with_its_system(run) -> None:
    report = validate_run_config(run, with_system=True)
    assert report.ok, report.error


@pytest.mark.parametrize("name", sorted(INVALID_RUNS), ids=str)
def test_invalid_run_config_reports_its_code(name) -> None:
    report = validate_run_config(FIXTURES / "runs" / "invalid" / name)
    assert report.error is not None and report.error.code == INVALID_RUNS[name], report.error


@pytest.mark.parametrize(
    ("key", "version"), [("pressure_tensor", "0.1.1"), ("pressure_molecular", "0.1.3")]
)
def test_pressure_columns_need_a_periodic_system(tmp_path: Path, key: str, version: str) -> None:
    """The optional pressure columns on a non-periodic package are E_INCOMPATIBLE."""
    text = (FIXTURES / "runs" / "harmonic-nve.toml").read_text()
    text = text.replace(
        '"../valid/harmonic-3d"',
        f'"{os.path.relpath(FIXTURES / "valid" / "harmonic-3d", tmp_path)}"',
    )
    text += (
        '\n[output]\ndirectory = "out"\n\n'
        f'[output.thermo]\nfile = "t.tsv"\nevery = 1\n{key} = true\n'
    )
    run = tmp_path / "run.toml"
    run.write_text(text.replace('spec_version = "0.1.0"', f'spec_version = "{version}"'))
    report = validate_run_config(run, with_system=True)
    assert report.error is not None and report.error.code == "E_INCOMPATIBLE"
    assert report.error.location == f"/output/thermo/{key}"


def _run_on(tmp_path: Path, run: str, package: str, edit) -> str | None:
    """Error code of the fixture run `run`, edited, on the fixture package `package`."""
    doc = (FIXTURES / "runs" / run).read_text()
    lines = [
        f'system = "{os.path.relpath(FIXTURES / "valid" / package, tmp_path)}"'
        if line.startswith("system = ")
        else line
        for line in doc.splitlines()
    ]
    path = tmp_path / "run.toml"
    path.write_text(edit("\n".join(lines) + "\n"))
    error = validate_run_config(path, with_system=True).error
    return None if error is None else error.code


WALL = "max_distance_nm = 0.02"
DRUDE_TABLE = f"[drude]\ntemperature_K = 1.0\ntau_ps = 0.05\n{WALL}\n"
THERMOSTAT = '[thermostat]\nkind = "nose-hoover-chain"\ntemperature_K = 300.0\ntau_ps = 0.2\n'
LANGEVIN = '[thermostat]\nkind = "langevin"\ntemperature_K = 300.0\nfriction_per_ps = 1.0\n'


def _without_drude_table(text: str) -> str:
    assert DRUDE_TABLE in text
    return text.replace(DRUDE_TABLE, "")


def _nve(text: str) -> str:
    assert THERMOSTAT in text
    return text.replace(THERMOSTAT, "").replace(DRUDE_TABLE, f"[drude]\n{WALL}\n")


def _langevin(text: str) -> str:
    return (
        text.replace("velocity-verlet", "langevin-baoab")
        .replace(THERMOSTAT, LANGEVIN)
        .replace("tau_ps = 0.05", "friction_per_ps = 20.0")
    )


@pytest.mark.parametrize(
    ("package", "edit", "code"),
    [
        ("drude-li-water", lambda t: t, None),
        ("drude-li-water", _nve, None),
        ("drude-li-water", lambda t: _nve(t).replace(WALL, ""), None),
        ("drude-li-water", _langevin, None),
        ("drude-li-water", lambda t: t.replace(WALL, ""), None),
        ("drude-li-water", _without_drude_table, "E_INCOMPATIBLE"),
        ("water-2", lambda t: t, "E_INCOMPATIBLE"),
        ("water-2", _without_drude_table, None),
    ],
    ids=["nhc", "nve", "nve-empty", "langevin", "no-wall", "no-table", "no-drude", "plain"],
)
def test_drude_table_and_package_go_together(tmp_path: Path, package, edit, code) -> None:
    assert _run_on(tmp_path, "drude-nvt.toml", package, edit) == code


@pytest.mark.parametrize("version", ["0.1.0", "0.1.3", "0.2.0", "0.2.7"])
def test_a_02_reader_accepts_01_and_02(tmp_path: Path, version: str) -> None:
    doc = copy.deepcopy(load_system(FIXTURES / "valid" / "water-2"))
    doc["spec_version"] = version
    (tmp_path / "system.json").write_text(json.dumps(doc))
    shutil.copyfile(FIXTURES / "valid" / "water-2" / "positions.npy", tmp_path / "positions.npy")
    assert validate_system_package(tmp_path).ok


@pytest.mark.parametrize("version", ["0.0.9", "0.3.0", "0.10.0", "1.2.0"])
def test_a_02_reader_rejects_other_versions(tmp_path: Path, version: str) -> None:
    doc = dict(load_system(FIXTURES / "valid" / "water-2"), spec_version=version)
    (tmp_path / "system.json").write_text(json.dumps(doc))
    error = validate_system_package(tmp_path).error
    assert error is not None and error.code == "E_VERSION"


@pytest.mark.parametrize("key", ["drude", "lj_species_scale", "atom"])
def test_every_02_key_is_refused_in_a_01_file(tmp_path: Path, key: str) -> None:
    """Each key alone, with the others removed: none of them hides behind another."""
    doc = load_system(FIXTURES / "valid" / "drude-li-water")
    doc["spec_version"] = "0.1.3"
    ff = doc["forcefield"]
    for other in {"drude", "lj_species_scale"} - {key}:
        del ff[other]
    if key != "atom":
        for mtype in doc["molecule_types"].values():
            for atom in mtype["atoms"]:
                atom.pop("drude", None)
    (tmp_path / "system.json").write_text(json.dumps(doc))
    error = validate_system_package(tmp_path).error
    assert error is not None and error.code == "E_SCHEMA", error


def test_a_species_scale_needs_no_drude_particles(tmp_path: Path) -> None:
    doc = load_system(FIXTURES / "valid" / "water-2")
    doc["spec_version"] = "0.2.0"
    doc["forcefield"]["lj_species_scale"] = [
        {"molecule_types": ["SPCFw", "SPCFw"], "epsilon_scale": 0.0}
    ]
    (tmp_path / "system.json").write_text(json.dumps(doc))
    shutil.copyfile(FIXTURES / "valid" / "water-2" / "positions.npy", tmp_path / "positions.npy")
    assert validate_system_package(tmp_path).ok
