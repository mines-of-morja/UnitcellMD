"""Tests of qbuilds: which build a queue job runs on, and whether it writes what the job asks for
(#117). Fake bridge trees and git repositories in tmp_path; no OpenMM, no GPU."""

from __future__ import annotations

import subprocess
from pathlib import Path

import pytest
import qbuilds as qb
import ucmd_queue as q

NEW_BACKEND = '''"""A bridge from ucmd-engine#9 on."""
OUTPUT_KEYS = {
    "trajectory": ("file", "every", "velocities", "forces", "precision"),
    "thermo": ("file", "every", "pressure_tensor", "pressure_molecular"),
    "checkpoint": ("file", "every"),
}
'''
OLD_BACKEND = '"""A bridge from before ucmd-engine#9: no list of its outputs."""\n'

STUDY = """[study]
question = "q"

[run_template.output]
directory = "out"

[run_template.output.thermo]
file = "thermo.tsv"
every = 1000

[run_template.output.trajectory]
file = "trajectory.h5"
every = 10000
precision = "float32"
velocities = true
forces = false
"""


@pytest.fixture(autouse=True)
def no_machine_profile(tmp_path: Path, monkeypatch) -> None:
    """Hermetic: no UCMD_MACHINE_PROFILE and an empty home, so no default profile of this machine."""
    monkeypatch.delenv("UCMD_MACHINE_PROFILE", raising=False)
    monkeypatch.setenv("HOME", str(tmp_path / "home"))


def make_tree(root: Path, backend: str) -> Path:
    """An engine tree with a bridge and its docker wrapper; returns the wrapper."""
    src = root / "bridge" / "src" / "ucmd_bridge"
    src.mkdir(parents=True)
    (src / "openmm_backend.py").write_text(backend)
    wrapper = root / "bridge" / "docker" / "ucmd-openmm-docker-hip.sh"
    wrapper.parent.mkdir()
    wrapper.write_text("#!/bin/sh\n")
    return wrapper


def make_profile(path: Path, wrapper: Path) -> Path:
    path.write_text(
        f'[executables]\nucmd-openmm = "{wrapper}"\n\n'
        '[backend]\nkind = "openmm"\nplatform = "HIP"\nprecision = "mixed"\n'
    )
    return path


def git(tree: Path, *args: str) -> str:
    env = {"GIT_AUTHOR_NAME": "t", "GIT_AUTHOR_EMAIL": "t@t", "GIT_COMMITTER_NAME": "t",
           "GIT_COMMITTER_EMAIL": "t@t", "HOME": str(tree), "PATH": "/usr/bin:/bin"}  # fmt: skip
    return subprocess.run(
        ["git", "-C", str(tree), *args], capture_output=True, text=True, check=True, env=env
    ).stdout.strip()


def legacy_repo(root: Path) -> tuple[Path, str, str]:
    """A git tree with an old bridge: commit `inside` is in HEAD, commit `outside` is not."""
    wrapper = make_tree(root, OLD_BACKEND)
    git(root, "init", "-q", "-b", "main")
    git(root, "add", "-A")
    git(root, "commit", "-q", "-m", "old bridge")
    inside = git(root, "rev-parse", "HEAD")
    git(root, "checkout", "-q", "-b", "side")
    (root / "later.txt").write_text("x\n")
    git(root, "add", "-A")
    git(root, "commit", "-q", "-m", "on a side branch")
    outside = git(root, "rev-parse", "HEAD")
    git(root, "checkout", "-q", "main")
    return wrapper, inside, outside


def test_requested_outputs_leave_out_directory_and_false_keys() -> None:
    output = {"directory": "out", "trajectory": {"file": "t.h5", "velocities": True,
              "forces": False}, "thermo": {"pressure_tensor": True}}  # fmt: skip
    assert qb.requested_outputs(output) == [
        "thermo.pressure_tensor", "trajectory.file", "trajectory.velocities"]  # fmt: skip
    assert qb.requested_outputs(None) == []
    assert qb.requested_outputs({"movie": "x.mp4"}) == ["movie"]


def test_the_bridge_is_found_from_the_docker_wrapper_and_from_the_venv(tmp_path: Path) -> None:
    wrapper = make_tree(tmp_path / "eng", NEW_BACKEND)
    assert qb.bridge_dir(wrapper) == tmp_path / "eng" / "bridge"
    venv = tmp_path / "eng" / "bridge" / ".venv" / "bin" / "ucmd-openmm"
    venv.parent.mkdir(parents=True)
    venv.write_text("")
    assert qb.bridge_dir(venv) == tmp_path / "eng" / "bridge"
    assert qb.bridge_dir(tmp_path / "elsewhere" / "ucmd-openmm") is None


def test_the_output_list_is_read_without_importing_the_bridge(tmp_path: Path) -> None:
    new = make_tree(tmp_path / "new", NEW_BACKEND).parent.parent / "src/ucmd_bridge"
    keys = qb.output_keys(new / "openmm_backend.py")
    assert keys["trajectory"] == ("file", "every", "velocities", "forces", "precision")
    old = make_tree(tmp_path / "old", OLD_BACKEND).parent.parent / "src/ucmd_bridge"
    assert qb.output_keys(old / "openmm_backend.py") is None


def test_a_profile_without_openmm_runs_the_cpu_engine(tmp_path: Path) -> None:
    assert qb.build_of_profile(None).backend == "cpu"
    cpu = tmp_path / "machine-cpu.toml"
    cpu.write_text("threads = 8\n")
    build = qb.build_of_profile(cpu)
    assert build.backend == "cpu"
    assert qb.judge(["trajectory.velocities"], build) == (qb.OK, [])


def test_a_bridge_with_an_output_list_refuses_what_is_not_on_it(tmp_path: Path) -> None:
    profile = make_profile(tmp_path / "p.toml", make_tree(tmp_path / "eng", NEW_BACKEND))
    build = qb.build_of_profile(profile)
    assert build.refuses_unknown and "trajectory.velocities" in build.writes
    assert qb.judge(["trajectory.velocities", "thermo.pressure_tensor"], build) == (qb.OK, [])
    assert qb.judge(["trajectory.charges"], build) == (qb.REFUSED, ["trajectory.charges"])


def test_an_old_bridge_writes_an_output_only_with_the_commit_that_added_it(tmp_path: Path) -> None:
    wrapper, inside, outside = legacy_repo(tmp_path / "scan")
    profile = make_profile(tmp_path / "p.toml", wrapper)
    legacy = {"trajectory.velocities": inside, "trajectory.forces": outside}
    build = qb.build_of_profile(profile, legacy)
    assert not build.refuses_unknown and build.commit == inside[: len(build.commit)]
    assert "trajectory.velocities" in build.writes and "trajectory.forces" not in build.writes
    assert qb.judge(["trajectory.file", "trajectory.velocities"], build) == (qb.OK, [])
    verdict, missing = qb.judge(["trajectory.forces", "trajectory.velocities"], build)
    assert (verdict, missing) == (qb.AT_RISK, ["trajectory.forces"])
    assert "AT RISK" in qb.explain(verdict, missing) and "trajectory.forces" in qb.explain(
        verdict, missing
    )


def test_an_old_bridge_outside_git_cannot_be_judged(tmp_path: Path) -> None:
    profile = make_profile(tmp_path / "p.toml", make_tree(tmp_path / "copy", OLD_BACKEND))
    build = qb.build_of_profile(profile)
    assert build.writes is None and build.commit is None
    assert qb.judge(["trajectory.velocities"], build)[0] == qb.UNKNOWN


def test_a_tag_without_a_profile_runs_with_the_default_profile(tmp_path, monkeypatch) -> None:
    monkeypatch.setenv("UCMD_MACHINE_PROFILE", str(tmp_path / "machine.toml"))
    assert qb.profile_of({"profile": "~/p.toml"}) == Path.home() / "p.toml"
    assert qb.profile_of({}) == tmp_path / "machine.toml"
    monkeypatch.delenv("UCMD_MACHINE_PROFILE")
    monkeypatch.setenv("HOME", str(tmp_path))
    assert qb.profile_of({}) is None
    (tmp_path / ".config" / "ucmd").mkdir(parents=True)
    (tmp_path / ".config" / "ucmd" / "machine.toml").write_text("threads = 2\n")
    assert qb.profile_of({}) == tmp_path / ".config" / "ucmd" / "machine.toml"


def test_an_unreadable_output_list_is_unknown_not_a_crash(tmp_path: Path) -> None:
    profile = make_profile(tmp_path / "p.toml", make_tree(tmp_path / "eng", "OUTPUT_KEYS = f()\n"))
    build = qb.build_of_profile(profile)
    assert build.writes is None and "output list" in build.problem
    assert qb.judge(["trajectory.velocities"], build)[0] == qb.UNKNOWN


def test_a_profile_that_names_no_bridge_is_reported(tmp_path: Path) -> None:
    profile = tmp_path / "p.toml"
    profile.write_text('[backend]\nkind = "openmm"\n')
    build = qb.build_of_profile(profile)
    assert build.writes is None and "names no" in build.problem
    assert qb.build_of_profile(tmp_path / "missing.toml").backend == "?"


@pytest.fixture
def machine(tmp_path: Path) -> tuple[dict, Path, dict[str, str]]:
    """A config with a GPU worker on an old bridge that lacks velocities (as the queue's
    gpu-hip-mixed in #117) and one with an output list; a study that asks for velocities; and the
    commit that would add velocities, which the old tree does not contain."""
    old, _inside, outside = legacy_repo(tmp_path / "scan")
    new = make_tree(tmp_path / "pol", NEW_BACKEND)
    cfg = {
        "worker": [
            {"name": "gpu", "provides": ["gpu-old", "gpu-new"], "tags": {
                "gpu-old": {"profile": str(make_profile(tmp_path / "old.toml", old)),
                            "ucmd": "~/.cache/old/ucmd"},
                "gpu-new": {"profile": str(make_profile(tmp_path / "new.toml", new))}}},
            {"name": "cpu", "provides": ["cpu"], "tags": {}},
        ]
    }  # fmt: skip
    studies = tmp_path / "studies"
    (studies / "s1").mkdir(parents=True)
    (studies / "s1" / "study.toml").write_text(STUDY)
    return cfg, studies, {"trajectory.velocities": outside}


def test_preflight_names_the_build_and_flags_a_study_on_an_old_bridge(machine, monkeypatch) -> None:
    cfg, studies, legacy = machine
    monkeypatch.setattr(qb, "LEGACY_OUTPUTS", legacy)
    jobs = [
        {"id": "j1", "state": "running", "needs": "gpu-old", "kind": "study", "study": "s1"},
        {"id": "j2", "state": "queued", "needs": "gpu-new", "kind": "study", "study": "s1"},
        {"id": "j3", "state": "queued", "needs": "gpu-old", "kind": "command", "study": None,
         "argv": ["bash", "run.sh"]},
        {"id": "j4", "state": "queued", "needs": "cpu", "kind": "command", "study": None,
         "argv": ["true"]},
        {"id": "j5", "state": "queued", "needs": "gpu-x", "kind": "study", "study": "s1"},
    ]  # fmt: skip
    (studies.parent / "run.sh").write_text("UCMD_MACHINE_PROFILE=own.toml ucmd run run.toml\n")
    e = {x["job"]: x for x in qb.preflight(cfg, jobs, studies, studies.parent)}
    assert e["j1"]["asks"] == ["thermo.every", "thermo.file", "trajectory.every",
                               "trajectory.file", "trajectory.precision", "trajectory.velocities"]  # fmt: skip
    (w,) = e["j1"]["workers"]
    assert (w["verdict"], w["missing"]) == (qb.AT_RISK, ["trajectory.velocities"])
    assert w["ucmd"] == "~/.cache/old/ucmd" and "no output list" in w["build"]
    assert e["j2"]["workers"][0]["verdict"] == qb.OK
    assert e["j3"]["workers"][0]["verdict"] == qb.SCRIPT
    assert "sets its own machine profile" in e["j3"]["hint"]
    assert qb.only_cpu(e["j4"]) and not qb.only_cpu(e["j1"])
    assert e["j5"]["workers"] == []
    text = qb.format_preflight(list(e.values()))
    assert "asks: trajectory.velocities" in text and "AT RISK" in text
    assert "no worker on this machine provides this tag" in text
    assert qb.warnings_for_study(cfg, studies, "s1", "gpu-new") == []
    (line,) = qb.warnings_for_study(cfg, studies, "s1", "gpu-old")
    assert line.startswith("gpu runs gpu-old with bridge") and "trajectory.velocities" in line
    assert qb.warnings_for_study(cfg, studies, "missing-study", "gpu-old") == []


def test_preflight_and_submit_on_the_command_line(machine, monkeypatch, tmp_path, capsys) -> None:
    cfg, studies, legacy = machine
    monkeypatch.setattr(qb, "LEGACY_OUTPUTS", legacy)
    old = cfg["worker"][0]["tags"]["gpu-old"]["profile"]
    new = cfg["worker"][0]["tags"]["gpu-new"]["profile"]
    path = tmp_path / "queue.toml"
    path.write_text(
        f'[server]\nspool = "{tmp_path}/q"\n[node]\nstudies_dir = "{studies}"\n'
        '[[worker]]\nname = "gpu"\nprovides = ["gpu-old", "gpu-new"]\n'
        f'[worker.tags.gpu-old]\nprofile = "{old}"\n'
        f'[worker.tags.gpu-new]\nprofile = "{new}"\n'
    )
    run = lambda *a: q.main(["--config", str(path), *a])
    assert run("preflight") == 0
    assert "no open jobs" in capsys.readouterr().out
    assert run("submit", "study", "s1", "--needs", "gpu-new", "--as", "t") == 0
    assert "warning" not in capsys.readouterr().err
    assert run("preflight") == 0
    assert run("submit", "study", "s1", "--needs", "gpu-old", "--as", "t") == 0
    out = capsys.readouterr()
    assert "warning: gpu runs gpu-old" in out.err and "trajectory.velocities" in out.err
    assert "s1" in out.out  # submitted all the same: the warning decides nothing
    assert run("preflight") == 1
    assert "AT RISK" in capsys.readouterr().out
    assert run("preflight", "--json") == 1
    assert '"verdict": "at risk"' in capsys.readouterr().out
