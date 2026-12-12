"""Tests of tools/study/runs_on_ext4.sh in a throwaway workspace (no queue server needed).

ucmd-builder/.venv/bin/pytest tools/study/test_runs_on_ext4.py
"""

from __future__ import annotations

import json
import os
import subprocess
import sys
from pathlib import Path

import pytest

SCRIPT = Path(__file__).parent / "runs_on_ext4.sh"
NAME = "2026-01-01_test"


@pytest.fixture
def ws(tmp_path: Path) -> dict[str, Path]:
    repo = tmp_path / "repo"
    study = repo / "studies" / NAME
    (study / "runs/a/T20C/out").mkdir(parents=True)
    (study / "study.toml").write_text('[study]\nquestion = "test"\n')
    (study / "runs/a/T20C/out/thermo.tsv").write_bytes(os.urandom(300_000))
    (study / "views").mkdir()
    (study / "views/a").symlink_to("../runs/a")
    (repo / "queue/jobs").mkdir(parents=True)
    return {"repo": repo, "study": study, "dest": tmp_path / "ext4" / "ucmd-runs"}


def run(ws: dict[str, Path], *args: str) -> subprocess.CompletedProcess:
    return subprocess.run(
        [str(SCRIPT), "--dest", str(ws["dest"]), *args, str(ws["study"])],
        capture_output=True,
        text=True,
        check=False,
    )


def job(ws: dict[str, Path], state: str, study: str = NAME) -> None:
    doc = {"id": "j20260101-000000-abcd", "study": study, "state": state, "claimed_by": "w"}
    (ws["repo"] / "queue/jobs/j20260101-000000-abcd.json").write_text(json.dumps(doc))


def originals(ws: dict[str, Path]) -> list[Path]:
    keep = ws["repo"] / ".study-originals"
    return sorted(keep.iterdir()) if keep.exists() else []


def test_dry_run_changes_nothing(ws) -> None:
    r = run(ws, "--dry-run")
    assert r.returncode == 0, r.stderr
    assert "dry run" in r.stdout
    assert ws["study"].is_dir() and not ws["study"].is_symlink()
    assert not ws["dest"].exists() and not originals(ws)


def test_moves_the_folder_leaves_a_link_and_keeps_the_original(ws) -> None:
    data = (ws["study"] / "runs/a/T20C/out/thermo.tsv").read_bytes()
    r = run(ws)
    assert r.returncode == 0, r.stderr
    target = ws["dest"] / NAME
    assert ws["study"].is_symlink() and ws["study"].resolve() == target.resolve()
    assert (target / "runs/a/T20C/out/thermo.tsv").read_bytes() == data
    assert os.readlink(target / "views/a") == "../runs/a"  # relative links stay links
    (kept,) = originals(ws)
    assert kept.name.startswith(f"{NAME}.ntfs-")
    assert (kept / "runs/a/T20C/out/thermo.tsv").read_bytes() == data
    assert not (ws["dest"] / f".{NAME}.partial").exists()
    # a second call is a no-op
    again = run(ws)
    assert again.returncode == 0 and "already a symlink" in again.stdout


@pytest.mark.parametrize("state", ["running", "claimed"])
def test_refuses_while_a_job_of_the_study_is_active(ws, state) -> None:
    job(ws, state)
    r = run(ws)
    assert r.returncode == 1 and "busy" in r.stderr
    assert ws["study"].is_dir() and not ws["study"].is_symlink()
    assert not (ws["dest"] / NAME).exists()


def test_a_queued_job_needs_allow_queued_and_other_studies_do_not_matter(ws) -> None:
    job(ws, "running", study="2026-01-02_other")
    assert run(ws, "--dry-run").returncode == 0
    job(ws, "queued")
    assert run(ws).returncode == 1
    assert run(ws, "--allow-queued").returncode == 0
    assert ws["study"].is_symlink()


def test_refuses_while_the_driver_runs(ws) -> None:
    # a living process whose command line names ucmd_study
    proc = subprocess.Popen([sys.executable, "-c", "import time; time.sleep(30)", "ucmd_study"])
    try:
        (ws["study"] / "driver.pid").write_text(f"{proc.pid}\n")
        r = run(ws)
        assert r.returncode == 1 and "driver" in r.stderr
    finally:
        proc.kill()
        proc.wait()
    assert run(ws).returncode == 0  # a stale driver.pid does not block


@pytest.mark.skipif(os.geteuid() == 0, reason="root reads every file")
def test_an_unreadable_file_aborts_and_removes_the_partial_copy(ws) -> None:
    bad = ws["study"] / "runs/a/T20C/out/thermo.tsv"
    bad.chmod(0)
    try:
        r = run(ws)
    finally:
        bad.chmod(0o644)
    assert r.returncode == 1 and "nothing changed" in r.stderr
    assert ws["study"].is_dir() and not ws["study"].is_symlink()
    assert not (ws["dest"] / NAME).exists() and not (ws["dest"] / f".{NAME}.partial").exists()
    assert not originals(ws)


def test_refuses_an_existing_target(ws) -> None:
    (ws["dest"] / NAME).mkdir(parents=True)
    r = run(ws)
    assert r.returncode == 1 and "exists already" in r.stderr
    assert not ws["study"].is_symlink()
