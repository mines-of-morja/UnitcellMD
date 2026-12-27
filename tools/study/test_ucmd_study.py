"""Tests of the study driver with a fake builder and a fake engine (no MD is run).

ucmd-builder/.venv/bin/pytest tools/study      # any Python ≥ 3.11 with pytest
"""

from __future__ import annotations

import json
import os
import signal
import stat
import subprocess
import sys
import threading
import time
import tomllib
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).parent))
import ucmd_study as us

FAKE = r'''#!{python}
"""Fake ucmd / ucmd-build for the study tests."""
import json, os, sys, tomllib
from pathlib import Path
args = sys.argv[1:]
log = Path(os.environ["FAKE_LOG"])
with log.open("a") as fh:
    fh.write(" ".join([Path(sys.argv[0]).name] + args) + "\n")
if args == ["--version"]:
    print("ucmd 0.0.0 (fake)" if Path(sys.argv[0]).name == "ucmd" else "ucmd-builder fake")
    sys.exit(0)
cmd = args[0]
if cmd == "build":   # ucmd-build build recipe.toml -o built.ucsys
    out = Path(args[3]); out.mkdir()
    doc = {"atom_count": 12}
    if os.environ.get("FAKE_BUILD_DRUDE"):  # a polarizable package (spec 0.2.0)
        doc["molecule_types"] = {"X": {"atoms": [{"mass_amu": 16.0, "drude": {"charge_e": -1.0}}]}}
        doc["components"] = [{"molecule_type": "X", "count": 12}]
    (out / "system.json").write_text(json.dumps(doc))
elif cmd == "check":
    sys.exit(0)
elif cmd == "minimize":
    out = Path(args[3]); out.mkdir()
    (out / "system.json").write_text(json.dumps({"atom_count": 12}))
elif cmd == "run":
    doc = tomllib.loads(Path(args[1]).read_text())
    T = doc["thermostat"]["temperature_K"]
    out = Path("out"); out.mkdir(exist_ok=True)
    stop_at = int(os.environ.get("FAKE_STOP_AT", "-1"))
    hang_at = int(os.environ.get("FAKE_HANG_AT", "-1"))
    restart = "--restart" in args
    drude = "drude" in doc
    start = 50 if restart else 0
    mode = "a" if restart else "w"
    with (out / "thermo.tsv").open(mode) as fh:
        if not restart:
            fh.write("# step\ttime_ps\tpotential_kjmol\ttotal_kjmol\tconserved_energy_kjmol"
                     "\ttemperature_K\tpressure_bar"
                     + ("\tdrude_temperature_K\tdrude_max_distance_nm" if drude else "") + "\n")
        for step in range(start, doc["run"]["steps"] + 1, 10):
            if step == stop_at and not restart:
                (out / "checkpoint.ucchk").write_text("ckpt")
                sys.exit(143)
            if step == hang_at and not restart:  # a hung GPU: no output, no exit
                fh.flush()
                (out / "checkpoint.ucchk").write_text("ckpt")
                import signal, subprocess, time
                signal.signal(signal.SIGTERM, signal.SIG_IGN)  # stuck: only SIGKILL ends it
                helper = subprocess.Popen([sys.executable, "-c", "import time; time.sleep(600)"])
                Path(os.environ["FAKE_HELPER_PID"]).write_text(str(helper.pid))
                time.sleep(600)
            fh.write(f"{step}\t{step / 1000}\t-5.0\t-1.0\t-1.0\t{T}\t{T - 300}"
                     + (f"\t{doc['drude']['temperature_K']}\t0.01" if drude else "") + "\n")
    (out / "checkpoint.ucchk").write_text("ckpt")
sys.exit(0)
'''


@pytest.fixture
def study(tmp_path: Path, monkeypatch) -> Path:
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    for name in ("ucmd", "ucmd-build"):
        exe = bin_dir / name
        exe.write_text(FAKE.replace("{python}", sys.executable))
        exe.chmod(exe.stat().st_mode | stat.S_IXUSR)
    profile = tmp_path / "machine.toml"
    profile.write_text(
        f'[executables]\nucmd = "{bin_dir / "ucmd"}"\nucmd-build = "{bin_dir / "ucmd-build"}"\n'
    )
    monkeypatch.setenv("UCMD_MACHINE_PROFILE", str(profile))
    monkeypatch.setenv("FAKE_LOG", str(tmp_path / "calls.log"))
    monkeypatch.delenv("FAKE_STOP_AT", raising=False)
    monkeypatch.delenv("FAKE_HANG_AT", raising=False)
    monkeypatch.setenv("FAKE_HELPER_PID", str(tmp_path / "helper.pid"))
    studies = tmp_path / "studies"
    monkeypatch.setattr(us, "STUDIES", studies)
    recipes = tmp_path / "recipes"
    recipes.mkdir()
    for name in ("mixa_1.0M", "mixa_0.5M", "mixb_1.0M"):
        (recipes / f"{name}.toml").write_text(f'name = "{name}"\n')
    d = studies / "2026-01-01_test"
    d.mkdir(parents=True)
    text = (
        (Path(us.WORKSPACE) / "studies/2026-11-17_ec-temperature-scan/study.toml")
        .read_text()
        .replace('"../../ucmd-builder/examples/EC/recipes/*.toml"', '"../../recipes/*.toml"')
        .replace("temperature_C = [-10, 0, 10, 20, 30, 40, 50]", "temperature_C = [-10, 20]")
        .replace("steps = 10000", "steps = 100")
    )
    (d / "study.toml").write_text(text)
    return d


def test_toml_writer_round_trips() -> None:
    doc = {
        "a": 1,
        "b": 2.0,
        "c": 'x"y',
        "d": [1.5, 2.5],
        "t": {"e": True, "u": {"f": 1e-5}},
        "p": [{"kind": "x", "v": 1}, {"kind": "y"}],
    }
    assert tomllib.loads(us.to_toml(doc)) == doc


def test_plan_order_seeds_and_run_toml(study: Path) -> None:
    s = us.load_study(study)
    ids = [t.id for t in s.tasks]
    # priority: 1.0 M first (both mixtures, both temperatures), then 0.5 M
    assert ids == [
        "mixa_1.0M/T-10C",
        "mixa_1.0M/T20C",
        "mixb_1.0M/T-10C",
        "mixb_1.0M/T20C",
        "mixa_0.5M/T-10C",
        "mixa_0.5M/T20C",
    ]
    task = s.tasks[0]
    assert task.system.labels == {"mixture": "mixa", "concentration_M": "1.0"}
    assert task.temperature_K == 263.15
    doc = tomllib.loads(us.run_toml(s, task))
    assert doc["system"] == "../../../systems/mixa_1.0M/minimized.ucsys"
    assert doc["velocities"]["temperature_K"] == doc["thermostat"]["temperature_K"] == 263.15
    assert doc["run"]["seed"] == us.seed_of(s, task)
    assert doc["providers"] == [
        {"kind": "force-field", "cutoff_nm": 1.4, "coulomb": "pme", "ewald_tolerance": 1e-5}
    ]
    # the seed depends on the run id only
    assert len({us.seed_of(s, t) for t in s.tasks}) == len(s.tasks)


def test_run_index_views_and_resume(study: Path, monkeypatch) -> None:
    monkeypatch.setenv("FAKE_STOP_AT", "50")  # every first attempt stops at step 50
    assert us.main(["run", str(study), "--nice", "0", "--max-runs", "1"]) == 0
    first = study / "runs/mixa_1.0M/T-10C"
    assert json.loads((first / "status.json").read_text())["state"] == "stopped"
    monkeypatch.setenv("FAKE_STOP_AT", "-1")
    assert us.main(["run", str(study), "--nice", "0"]) == 0
    status = json.loads((first / "status.json").read_text())
    assert status["state"] == "done" and status["seed"] == us.seed_of(
        us.load_study(study), us.load_study(study).tasks[0]
    )
    calls = (study.parents[1] / "calls.log").read_text()
    assert "run run.toml --restart out/checkpoint.ucchk" in calls  # continued, not restarted
    assert calls.count("ucmd-build build") == 3  # each system built once
    assert calls.count("minimize minimize.toml") == 3  # and minimized once
    summary = status["summary"]
    assert summary["temperature_K"]["mean"] == pytest.approx(263.15)
    assert summary["window_ps"] == [0.05, 0.1]
    index = json.loads((study / "index.json").read_text())
    assert index["counts"] == {"done": 6}
    text = (study / "INDEX.md").read_text()
    assert "6 of 6 runs done" in text and "### mixa" in text
    link = study / "views/by-temperature/T20C/mixb_1.0M"
    assert link.is_symlink() and link.resolve() == (study / "runs/mixb_1.0M/T20C").resolve()
    assert (study / "views/by-mixture/mixa/0.5M/T-10C/run.toml").is_file()
    assert "2026-01-01_test" in (us.STUDIES / "CATALOG.md").read_text()
    # a second driver run does nothing
    before = calls.count("\n")
    assert us.main(["run", str(study), "--nice", "0"]) == 0
    assert (study.parents[1] / "calls.log").read_text().count("\n") == before + 2  # --version


def test_a_changed_plan_is_refused_for_existing_runs(study: Path) -> None:
    assert us.main(["run", str(study), "--nice", "0", "--max-runs", "1"]) == 0
    toml = study / "study.toml"
    toml.write_text(toml.read_text().replace("tau_ps = 0.1", "tau_ps = 0.5"))
    first = study / "runs/mixa_1.0M/T-10C"
    status = json.loads((first / "status.json").read_text())
    status["state"] = "stopped"  # pretend it must continue
    (first / "status.json").write_text(json.dumps(status))
    us.main(["run", str(study), "--nice", "0", "--max-runs", "1"])
    status = json.loads((first / "status.json").read_text())
    assert status["state"] == "failed" and "differs from study.toml" in status["reason"]


def _alive(pid: int) -> bool:
    try:
        os.kill(pid, 0)
    except ProcessLookupError:
        return False
    # a zombie (killed, not yet reaped by its parent) counts as gone
    stat_file = Path(f"/proc/{pid}/stat")
    return not (stat_file.exists() and stat_file.read_text().split(") ")[1].startswith("Z"))


def test_the_watchdog_ends_a_hung_run_and_the_next_run_continues_it(
    study: Path, monkeypatch
) -> None:
    monkeypatch.setenv("FAKE_HANG_AT", "50")
    monkeypatch.setattr(us, "KILL_GRACE_S", 2.0)
    assert us.main(["run", str(study), "--nice", "0", "--stall-minutes", "0.02"]) == 0
    first = study / "runs/mixa_1.0M/T-10C"
    status = json.loads((first / "status.json").read_text())
    assert status["state"] == "stalled" and "watchdog" in status["reason"]
    # the whole process group is ended, including what the engine started (the container)
    helper = int((study.parents[1] / "helper.pid").read_text())
    time.sleep(0.2)
    assert not _alive(helper)
    # the study stops after a stall instead of hanging on the next run
    assert not (study / "runs/mixa_1.0M/T20C/status.json").exists()
    log = (study / "logs/driver.log").read_text()
    assert "watchdog: no output" in log and "stopping the study after a stall" in log
    # the next driver continues the stalled run from its checkpoint
    monkeypatch.setenv("FAKE_HANG_AT", "-1")
    assert us.main(["run", str(study), "--nice", "0", "--max-runs", "1"]) == 0
    status = json.loads((first / "status.json").read_text())
    assert status["state"] == "done" and "reason" not in status
    calls = (study.parents[1] / "calls.log").read_text()
    assert calls.count("run run.toml --restart out/checkpoint.ucchk") == 1


def test_retry_failed_continues_from_the_checkpoint(study: Path) -> None:
    assert us.main(["run", str(study), "--nice", "0", "--max-runs", "1"]) == 0
    first = study / "runs/mixa_1.0M/T-10C"
    status = json.loads((first / "status.json").read_text())
    status.update(state="failed", reason="engine exit 125; see run.log")
    (first / "status.json").write_text(json.dumps(status))
    us.main(["run", str(study), "--nice", "0", "--max-runs", "1"])  # skipped without the flag
    calls = (study.parents[1] / "calls.log").read_text()
    assert "--restart" not in calls
    us.main(["run", str(study), "--nice", "0", "--max-runs", "1", "--retry-failed"])
    calls = (study.parents[1] / "calls.log").read_text()
    assert "run run.toml --restart out/checkpoint.ucchk" in calls
    status = json.loads((first / "status.json").read_text())
    assert status["state"] == "done" and "reason" not in status


def test_a_fresh_restart_of_a_failed_run_drops_the_old_reason(study: Path) -> None:
    """EC rung, 2026-11-21: a run that failed before its first checkpoint starts afresh with
    --retry-failed; it finished (exit 0) but status.json still said "engine exit 1"."""
    assert us.main(["run", str(study), "--nice", "0", "--max-runs", "1"]) == 0
    first = study / "runs/mixa_1.0M/T-10C"
    (first / "out" / "checkpoint.ucchk").unlink()  # no checkpoint: the next attempt is fresh
    status = json.loads((first / "status.json").read_text())
    status.update(state="failed", reason="engine exit 1; see run.log", exit=1)
    (first / "status.json").write_text(json.dumps(status))
    us.main(["run", str(study), "--nice", "0", "--max-runs", "1", "--retry-failed"])
    calls = (study.parents[1] / "calls.log").read_text()
    assert "--restart" not in calls
    status = json.loads((first / "status.json").read_text())
    assert status["state"] == "done" and status["exit"] == 0
    assert "reason" not in status
    # the index shows no reason for a done run either
    index = json.loads((study / "index.json").read_text())
    done = [r for r in index["runs"] if r["state"] == "done"]
    assert done and all("reason" not in r for r in done)


def test_summary_skips_rows_without_a_value(tmp_path: Path) -> None:
    thermo = tmp_path / "thermo.tsv"
    thermo.write_text(
        "# step\ttime_ps\ttemperature_K\tpressure_bar\tvolume_nm3\n"
        "0\t0.0\t300\t5.0\t80.0\n"
        "1\t1.0\t300\tnan\t80.0\n"
        "2\t2.0\t300\t1.0\t80.0\n"
        "3\t3.0\t300\tnan\t80.0\n"
        "4\t4.0\t300\t3.0\t80.0\n"
    )
    s = us.summarize(thermo)  # the second half: t = 2, 3, 4
    assert s["rows"] == 3
    assert s["pressure_bar"]["mean"] == pytest.approx(2.0)
    assert s["pressure_bar"]["sd"] == pytest.approx(2.0**0.5)
    assert s["temperature_K"]["mean"] == pytest.approx(300.0)


def test_a_second_driver_is_refused(study: Path) -> None:
    (study / "driver.pid").write_text(f"{os.getpid()}\n")
    with pytest.raises(SystemExit, match="already running"):
        us.main(["run", str(study), "--nice", "0"])


def test_the_lock_is_in_logs_and_stop_finds_it(study: Path) -> None:
    lock = study / "logs" / "driver.pid"
    lock.parent.mkdir()
    lock.write_text(f"{os.getpid()}\n")
    with pytest.raises(SystemExit, match="already running"):
        us.main(["run", str(study), "--nice", "0"])
    sleeper = subprocess.Popen([sys.executable, "-c", "import time; time.sleep(30)"])
    try:
        lock.write_text(f"{sleeper.pid}\n")
        assert us.main(["stop", str(study)]) == 0
        assert sleeper.wait(timeout=10) == -signal.SIGTERM
    finally:
        sleeper.kill()
    lock.unlink()
    assert us.main(["run", str(study), "--nice", "0", "--max-runs", "1"]) == 0
    assert not lock.exists() and not (study / "driver.pid").exists()  # removed at the end


def test_no_index_writes_only_runs_systems_and_logs(study: Path, capsys) -> None:
    """A study shared read-only apart from runs/, systems/ and logs/ (another computer's worker)."""
    for name in ("runs", "systems", "logs"):
        (study / name).mkdir()
    readonly = [study, *(p for p in study.rglob("*") if p.is_dir() and p.name == "recipes")]
    for d in readonly:
        d.chmod(0o555)
    us.STUDIES.chmod(0o555)  # nor ../CATALOG.md
    try:
        assert us.main(["run", str(study), "--nice", "0", "--no-index"]) == 0
        capsys.readouterr()
        assert us.main(["status", str(study), "--json"]) == 0
    finally:
        for d in [*readonly, us.STUDIES]:
            d.chmod(0o755)
    printed = json.loads(capsys.readouterr().out)
    assert printed["counts"] == {"done": 6} and "bytes" not in printed
    assert not any((study / n).exists() for n in ("index.json", "INDEX.md", "views"))
    assert not (us.STUDIES / "CATALOG.md").exists()
    assert us.main(["status", str(study)]) == 0  # the owner rebuilds the index
    assert json.loads((study / "index.json").read_text())["counts"] == {"done": 6}


def test_system_mass_from_molecule_types_and_counts() -> None:
    doc = {
        "molecule_types": {
            "Li": {"atoms": [{"mass_amu": 6.941}]},
            "W": {"atoms": [{"mass_amu": 15.999}, {"mass_amu": 1.008}, {"mass_amu": 1.008}]},
        },
        "components": [{"molecule_type": "Li", "count": 2}, {"molecule_type": "W", "count": 10}],
    }
    assert us.system_mass_amu(doc) == pytest.approx(2 * 6.941 + 10 * 18.015)
    assert us.system_mass_amu({"atom_count": 3}) is None


def test_a_study_from_ready_packages_skips_build_and_minimization(study: Path) -> None:
    pkgs = study / "packages"
    (pkgs / "box_1.0M.ucsys").mkdir(parents=True)
    (pkgs / "box_1.0M.ucsys" / "system.json").write_text(json.dumps({"atom_count": 12}))
    toml = study / "study.toml"
    text = toml.read_text().replace(
        'recipes = "../../recipes/*.toml"', 'packages = "packages/*.ucsys"'
    )
    toml.write_text(text)
    assert us.main(["run", str(study), "--nice", "0"]) == 0
    calls = (study.parents[1] / "calls.log").read_text()
    assert "ucmd-build build" not in calls and "minimize" not in calls
    status = json.loads((study / "systems/box_1.0M/status.json").read_text())
    assert status["state"] == "minimized" and status["package"] == "packages/box_1.0M.ucsys"
    assert json.loads((study / "runs/box_1.0M/T-10C/status.json").read_text())["state"] == "done"


def test_a_ready_package_is_copied_where_times_and_modes_cannot_be_set(
    study: Path, monkeypatch
) -> None:
    """A remote worker writes an NTFS share as another account than the files' fixed owner: the
    data can be written, but setting times or modes is refused (EPERM)."""
    pkgs = study / "packages"
    (pkgs / "box_1.0M.ucsys" / "sub").mkdir(parents=True)
    (pkgs / "box_1.0M.ucsys" / "system.json").write_text(json.dumps({"atom_count": 12}))
    (pkgs / "box_1.0M.ucsys" / "sub" / "positions.npy").write_bytes(b"\x93NUMPY")
    toml = study / "study.toml"
    toml.write_text(
        toml.read_text().replace(
            'recipes = "../../recipes/*.toml"', 'packages = "packages/*.ucsys"'
        )
    )

    def refused(*args, **kwargs):
        raise PermissionError(1, "Operation not permitted")

    monkeypatch.setattr(os, "utime", refused)
    monkeypatch.setattr(os, "chmod", refused)
    assert us.main(["run", str(study), "--nice", "0"]) == 0
    copy = study / "systems/box_1.0M/minimized.ucsys"
    assert (copy / "sub" / "positions.npy").read_bytes() == b"\x93NUMPY"
    assert json.loads((study / "systems/box_1.0M/status.json").read_text())["state"] == "minimized"
    assert json.loads((study / "runs/box_1.0M/T-10C/status.json").read_text())["state"] == "done"


def test_only_runs_the_named_runs_and_refuses_unknown_ones(study: Path) -> None:
    """`--only` is how a queue job hands one run (or a few) to a machine."""
    assert us.main(["run", str(study), "--nice", "0", "--only", "mixb_1.0M/T20C"]) == 0
    index = json.loads((study / "index.json").read_text())
    assert index["counts"] == {"done": 1, "pending": 5}
    assert json.loads((study / "runs/mixb_1.0M/T20C/status.json").read_text())["state"] == "done"
    with pytest.raises(SystemExit, match="not in the plan"):
        us.main(["run", str(study), "--only", "nope/T20C"])


# -- polarizable (Drude) packages, spec 0.2.0 ---------------------------------------------------

DRUDE_SYSTEM = {
    "atom_count": 2,
    "molecule_types": {
        "Li": {"atoms": [{"mass_amu": 6.94}]},
        "X": {
            "atoms": [
                {
                    "mass_amu": 16.0,
                    "drude": {"charge_e": -1.0, "k_kjmol_nm2": 418400.0, "mass_amu": 0.4},
                }
            ]
        },
    },
    "components": [{"molecule_type": "Li", "count": 1}, {"molecule_type": "X", "count": 1}],
}
DRUDE_TABLE = "\n[run_template.drude]\ntemperature_K = 1.0\ntau_ps = 0.05\n"


def _ready_package_study(study: Path, system: dict, extra: str = "") -> None:
    pkg = study / "packages" / "box_1.0M.ucsys"
    pkg.mkdir(parents=True)
    (pkg / "system.json").write_text(json.dumps(system))
    toml = study / "study.toml"
    text = toml.read_text().replace(
        'recipes = "../../recipes/*.toml"', 'packages = "packages/*.ucsys"'
    )
    toml.write_text(text.replace('spec_version = "0.1.0"\n', "") + extra)


def test_drude_packages_are_recognized() -> None:
    assert us.has_drude(DRUDE_SYSTEM)
    assert not us.has_drude({"molecule_types": {"Li": {"atoms": [{"mass_amu": 6.94}]}}})
    assert not us.has_drude({})
    # the Drude mass is part of the atom's mass_amu (system-package.md §5.4): no double count
    assert us.system_mass_amu(DRUDE_SYSTEM) == pytest.approx(22.94)


def test_a_drude_table_gives_a_spec_0_2_0_run_toml(study: Path) -> None:
    _ready_package_study(study, DRUDE_SYSTEM, DRUDE_TABLE)
    s = us.load_study(study)
    doc = tomllib.loads(us.run_toml(s, s.tasks[0]))
    assert doc["spec_version"] == "0.2.0"
    # the Drude thermostat is not a scan variable: it keeps its own temperature
    assert doc["drude"] == {"temperature_K": 1.0, "tau_ps": 0.05}
    assert doc["thermostat"]["temperature_K"] == 263.15


def test_a_drude_study_runs_from_a_ready_package(study: Path) -> None:
    _ready_package_study(study, DRUDE_SYSTEM, DRUDE_TABLE)
    assert us.main(["run", str(study), "--nice", "0", "--max-runs", "1"]) == 0
    status = json.loads((study / "runs/box_1.0M/T-10C/status.json").read_text())
    assert status["state"] == "done"
    assert status["summary"]["drude_temperature_K"]["mean"] == pytest.approx(1.0)
    assert status["summary"]["drude_max_distance_nm"]["max"] == pytest.approx(0.01)
    text = (study / "INDEX.md").read_text()
    assert "⟨T_D⟩" in text


def test_a_drude_package_without_a_drude_table_is_refused_before_the_run(study: Path) -> None:
    _ready_package_study(study, DRUDE_SYSTEM)
    us.main(["run", str(study), "--nice", "0", "--max-runs", "1"])
    status = json.loads((study / "runs/box_1.0M/T-10C/status.json").read_text())
    assert status["state"] == "failed" and "[drude]" in status["reason"]
    calls = (study.parents[1] / "calls.log").read_text()
    assert "run run.toml" not in calls


def test_a_drude_table_without_drude_particles_is_refused_before_the_run(study: Path) -> None:
    _ready_package_study(study, {"atom_count": 12}, DRUDE_TABLE)
    us.main(["run", str(study), "--nice", "0", "--max-runs", "1"])
    status = json.loads((study / "runs/box_1.0M/T-10C/status.json").read_text())
    assert status["state"] == "failed" and "[drude]" in status["reason"]


def test_a_built_drude_package_is_not_minimized(study: Path, monkeypatch) -> None:
    """`ucmd minimize` refuses Drude packages (E_UNSUPPORTED); the driver says why, and where
    the way out is, instead of a bare "minimize exit 1"."""
    monkeypatch.setenv("FAKE_BUILD_DRUDE", "1")
    us.main(["run", str(study), "--nice", "0", "--max-runs", "1"])
    status = json.loads((study / "systems/mixa_1.0M/status.json").read_text())
    assert status["state"] == "failed"
    assert "Drude" in status["reason"] and "packages" in status["reason"]
    calls = (study.parents[1] / "calls.log").read_text()
    assert "minimize minimize.toml" not in calls


def test_summary_of_the_drude_columns(tmp_path: Path) -> None:
    thermo = tmp_path / "thermo.tsv"
    thermo.write_text(
        "# step\ttime_ps\ttemperature_K\tdrude_temperature_K\tdrude_max_distance_nm\n"
        "0\t0.0\t300\t0.5\t0.030\n"
        "1\t1.0\t300\t1.0\t0.010\n"
        "2\t2.0\t300\t1.2\t0.012\n"
        "3\t3.0\t300\t0.8\t0.011\n"
    )
    s = us.summarize(thermo)  # the second half: t = 1.5 .. 3
    assert s["drude_temperature_K"]["mean"] == pytest.approx(1.0)
    assert s["drude_max_distance_nm"]["max"] == pytest.approx(0.012)


def test_a_study_folder_that_is_a_symlink_keeps_its_relative_paths(
    study: Path, tmp_path: Path
) -> None:
    """Run data on another disk (tools/study/runs_on_ext4.sh): studies/<name> is a symlink to
    the moved folder. Paths in study.toml such as "../../recipes/*.toml" or
    "../<other study>/packages/*.ucsys" stay relative to studies/<name>, not to the target."""
    target = tmp_path / "ext4" / "ucmd-runs" / study.name  # deeper than studies/<name>
    target.parent.mkdir(parents=True)
    study.rename(target)
    study.symlink_to(target)
    assert us.main(["run", str(study), "--nice", "0", "--only", "mixa_1.0M/T20C"]) == 0
    # the data are written in the moved folder, through the link
    assert json.loads((target / "runs/mixa_1.0M/T20C/status.json").read_text())["state"] == "done"
    status = json.loads((target / "systems/mixa_1.0M/status.json").read_text())
    assert status["recipe"] == "../../recipes/mixa_1.0M.toml"

def _drude_template(study: Path) -> None:
    """The study's run template as a spec 0.2.0 run of a package with Drude particles."""
    toml = study / "study.toml"
    text = toml.read_text().replace(
        '[run_template]\nspec_version = "0.1.0"', '[run_template]\nspec_version = "0.2.0"'
    )
    text = text.replace(
        "[[run_template.providers]]",
        "[run_template.drude]\ntemperature_K = 1.0\ntau_ps = 0.05\n\n[[run_template.providers]]",
        1,
    )
    toml.write_text(text)


def test_a_drude_table_reaches_run_toml_unchanged(study: Path) -> None:
    """spec 0.2.0: `[drude]` has its own temperature (the Drude thermostat at 1 K); the driver
    fills in only the atoms' temperatures."""
    _drude_template(study)
    s = us.load_study(study)
    doc = tomllib.loads(us.run_toml(s, s.tasks[0]))
    assert doc["spec_version"] == "0.2.0"
    assert doc["drude"] == {"temperature_K": 1.0, "tau_ps": 0.05}
    assert doc["thermostat"]["temperature_K"] == doc["velocities"]["temperature_K"] == 263.15
    assert doc["thermostat"]["kind"] == "nose-hoover-chain"


def test_temperatures_per_system(study: Path) -> None:
    """`[scan.temperature_C_by_system]` replaces the scan's list for the systems it names (a neat
    liquid at the temperature of its reference, another at its own)."""
    toml = study / "study.toml"
    text = toml.read_text().replace(
        "[protocol]", '[scan.temperature_C_by_system]\n"mixb_1.0M" = [25]\n\n[protocol]', 1
    )
    toml.write_text(text)
    ids = [t.id for t in us.load_study(study).tasks]
    assert ids == [
        "mixa_1.0M/T-10C",
        "mixa_1.0M/T20C",
        "mixb_1.0M/T25C",
        "mixa_0.5M/T-10C",
        "mixa_0.5M/T20C",
    ]


def test_temperatures_of_an_unknown_system_are_refused(study: Path) -> None:
    toml = study / "study.toml"
    text = toml.read_text().replace(
        "[protocol]", '[scan.temperature_C_by_system]\n"mixc_1.0M" = [25]\n\n[protocol]', 1
    )
    toml.write_text(text)
    with pytest.raises(SystemExit, match="mixc_1.0M"):
        us.load_study(study)


# -- stops and failures while a system is prepared (UnitcellMD#155), repeated signals (#157) ---


def _drive(study: Path, retry_failed: bool = False, stop_during: str | None = None) -> dict:
    """The first run of the study with a driver in this process. `stop_during` sends the stop as
    soon as the fake program is in that command, which then waits (see `_slow`)."""
    plan = us.load_study(study)
    driver = us.Driver(plan, *us.find_executables(None), 0)
    marker = study.parents[1] / "waiting"

    def stop() -> None:
        while not marker.exists():
            time.sleep(0.01)
        os.kill(os.getpid(), signal.SIGTERM)

    before = {s: signal.getsignal(s) for s in (signal.SIGTERM, signal.SIGINT)}
    try:
        if stop_during:
            threading.Thread(target=stop, daemon=True).start()
        driver.run(None, retry_failed, [plan.tasks[0].id])
    finally:
        for s, handler in before.items():
            signal.signal(s, handler)
    return {
        "system": us.read_json(us.system_dir(plan, plan.tasks[0].system) / "status.json"),
        "run": us.read_json(us.run_dir(plan, plan.tasks[0]) / "status.json"),
    }


def _programs(study: Path) -> list[Path]:
    return [study.parents[1] / "bin" / name for name in ("ucmd", "ucmd-build")]


def _change(study: Path, command: str, code: str) -> dict[Path, str]:
    """Let the fake programs run `code` first when called with `command`; returns the originals."""
    good = {p: p.read_text() for p in _programs(study)}
    for path, text in good.items():
        new = text.replace(
            "cmd = args[0]\n", f"cmd = args[0]\nif cmd == {command!r}:\n    {code}\n"
        )
        assert new != text
        path.write_text(new)
    return good


@pytest.mark.parametrize("command", ["build", "minimize"])
def test_a_stop_while_a_system_is_prepared_is_no_failure(study: Path, command: str) -> None:
    marker = study.parents[1] / "waiting"
    good = _change(study, command, f"import time; open({str(marker)!r}, 'w'); time.sleep(60)")
    after = _drive(study, stop_during=command)
    assert after["system"]["state"] != "failed" and not after["run"]
    for path, text in good.items():
        path.write_text(text)
    after = _drive(study)  # an ordinary run continues, without --retry-failed
    assert after["system"]["state"] == "minimized" and after["run"]["state"] == "done"


@pytest.mark.parametrize("command", ["build", "minimize"])
def test_retry_failed_prepares_a_failed_system_again(study: Path, command: str) -> None:
    calls = study.parents[1] / "calls.log"
    good = _change(study, command, "sys.exit(1)")
    assert _drive(study)["system"]["reason"].startswith(f"{command} exit 1")
    for path, text in good.items():
        path.write_text(text)
    assert _drive(study)["system"]["state"] == "failed"  # only when asked to
    after = _drive(study, retry_failed=True)
    assert after["system"]["state"] == "minimized" and "reason" not in after["system"]
    assert after["run"]["state"] == "done"
    assert calls.read_text().count("ucmd-build build") == (2 if command == "build" else 1)


def test_a_failed_system_is_tried_once_per_driver_not_once_per_run(study: Path) -> None:
    _change(study, "build", "sys.exit(1)")
    us.main(["run", str(study), "--nice", "0"])
    calls = study.parents[1] / "calls.log"
    calls.write_text("")
    us.main(["run", str(study), "--nice", "0", "--retry-failed"])
    assert calls.read_text().count("ucmd-build build") == 3  # three systems, two runs each


def test_a_recipe_corrected_after_the_failure_is_built(study: Path) -> None:
    good = _change(study, "minimize", "sys.exit(1)")
    first = us.load_study(study).tasks[0].system
    assert _drive(study)["system"]["state"] == "failed"
    for path, text in good.items():
        path.write_text(text)
    first.recipe.write_text(first.recipe.read_text() + "# corrected\n")
    status = _drive(study, retry_failed=True)["system"]
    assert status["state"] == "minimized"
    assert status["recipe_sha256"] == us.sha256(first.recipe)
    calls = (study.parents[1] / "calls.log").read_text()
    assert calls.count("ucmd-build build") == 2


def test_stop_signals_in_a_row_are_one_request(study: Path, monkeypatch) -> None:
    """`timeout` signals the driver and then its group; the engine still writes its checkpoint."""

    class Child:
        def __init__(self) -> None:
            self.got: list = []

        def poll(self) -> None:
            return None

        def send_signal(self, signum: int) -> None:
            self.got.append(signum)

        def kill(self) -> None:
            self.got.append("kill")

    clock = [100.0]
    monkeypatch.setattr(us.time, "monotonic", lambda: clock[0])
    driver = us.Driver(us.load_study(study), *us.find_executables(None), 0)
    driver.child = child = Child()
    driver.request_stop(signal.SIGTERM, None)
    clock[0] += 0.5 * us.SAME_REQUEST_S
    driver.request_stop(signal.SIGTERM, None)
    assert child.got == [signal.SIGTERM]
    clock[0] += us.SAME_REQUEST_S
    driver.request_stop(signal.SIGTERM, None)
    assert child.got == [signal.SIGTERM, "kill"]
