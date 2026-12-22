"""Tests of update_checkout.py: a fast-forward of the live checkout past study folders that are links."""

from __future__ import annotations

import os
import subprocess
from pathlib import Path

import pytest
import update_checkout as uc

ENV = dict(
    os.environ,
    GIT_AUTHOR_NAME="t", GIT_AUTHOR_EMAIL="t@example.org",
    GIT_COMMITTER_NAME="t", GIT_COMMITTER_EMAIL="t@example.org",
    GIT_CONFIG_GLOBAL="/dev/null", GIT_CONFIG_SYSTEM="/dev/null",
)  # fmt: skip


def run(repo: Path, *args: str) -> str:
    return subprocess.run(
        ["git", "-C", str(repo), *args], check=True, capture_output=True, text=True, env=ENV
    ).stdout


def commit(repo: Path, files: dict[str, str | None], msg: str) -> None:
    for path, text in files.items():
        f = repo / path
        if text is None:
            run(repo, "rm", "-q", path)
        else:
            f.parent.mkdir(parents=True, exist_ok=True)
            f.write_text(text)
            run(repo, "add", path)
    run(repo, "commit", "-q", "-m", msg)


@pytest.fixture
def world(tmp_path: Path, monkeypatch) -> dict:
    """origin with main; a live clone whose studies/s1 is a link to a run folder elsewhere."""
    for key in ("GIT_AUTHOR_NAME", "GIT_AUTHOR_EMAIL", "GIT_COMMITTER_NAME", "GIT_COMMITTER_EMAIL",
                "GIT_CONFIG_GLOBAL", "GIT_CONFIG_SYSTEM"):  # fmt: skip
        monkeypatch.setenv(key, ENV[key])
    up = tmp_path / "up"
    up.mkdir()
    run(up, "init", "-q", "-b", "main")
    commit(up, {"tools/queue/qworker.py": "v1\n", "docs/a.md": "a\n", "old.txt": "old\n",
                "studies/s1/study.toml": "plan 1\n"}, "init")  # fmt: skip
    live = tmp_path / "live"
    subprocess.run(["git", "clone", "-q", str(up), str(live)], check=True, env=ENV)
    runs = tmp_path / "runs" / "s1"
    runs.mkdir(parents=True)
    (runs / "study.toml").write_text("plan 1\n")
    (runs / "data.h5").write_text("precious\n")
    for f in (live / "studies" / "s1").iterdir():
        f.unlink()
    (live / "studies" / "s1").rmdir()
    (live / "studies" / "s1").symlink_to(runs)
    return {"up": up, "live": live, "runs": runs}


def update(live: Path, *extra: str) -> int:
    return uc.main(["--repo", str(live), *extra])


def test_a_pull_through_a_link_is_refused_by_git_but_this_goes_through(world, capsys) -> None:
    up, live, runs = world["up"], world["live"], world["runs"]
    commit(up, {"docs/a.md": "a2\n", "studies/s1/gate.py": "gate\n", "old.txt": None}, "next")
    pull = subprocess.run(
        ["git", "-C", str(live), "pull", "-q"], check=False, capture_output=True, env=ENV
    )
    assert pull.returncode != 0  # the reason for this tool

    assert update(live) == 0
    out = capsys.readouterr().out
    assert run(live, "rev-parse", "HEAD") == run(up, "rev-parse", "HEAD")
    assert (live / "docs/a.md").read_text() == "a2\n"
    assert not (live / "old.txt").exists()
    assert (live / "studies/s1").is_symlink() and (runs / "data.h5").read_text() == "precious\n"
    assert not (runs / "gate.py").exists()  # never written behind the link
    assert "missing behind the link" in out and "studies/s1/gate.py" in out
    assert "queue code changed" not in out


def test_dry_run_changes_nothing(world, capsys) -> None:
    up, live = world["up"], world["live"]
    commit(up, {"docs/a.md": "a2\n"}, "next")
    head = run(live, "rev-parse", "HEAD")
    assert update(live, "--dry-run") == 0
    assert "would write 1" in capsys.readouterr().out
    assert run(live, "rev-parse", "HEAD") == head and (live / "docs/a.md").read_text() == "a\n"


def test_a_changed_tracked_file_means_someone_works_here(world, capsys) -> None:
    up, live = world["up"], world["live"]
    commit(up, {"docs/a.md": "a2\n"}, "next")
    (live / "tools/queue/qworker.py").write_text("half done\n")
    head = run(live, "rev-parse", "HEAD")
    assert update(live) == 2
    assert "tools/queue/qworker.py" in capsys.readouterr().err
    assert run(live, "rev-parse", "HEAD") == head
    assert (live / "tools/queue/qworker.py").read_text() == "half done\n"


def test_not_a_fast_forward_is_refused(world, capsys) -> None:
    up, live = world["up"], world["live"]
    commit(up, {"docs/a.md": "a2\n"}, "next")
    commit(live, {"docs/b.md": "local\n"}, "local commit")
    assert update(live) == 2
    assert "not a fast-forward" in capsys.readouterr().err


def test_another_branch_is_refused(world, capsys) -> None:
    live = world["live"]
    run(live, "switch", "-q", "-c", "other")
    assert update(live) == 2
    assert "not on 'main'" in capsys.readouterr().err


def test_an_untracked_file_with_other_content_is_not_overwritten(world, capsys) -> None:
    up, live = world["up"], world["live"]
    commit(up, {"docs/new.md": "from main\n"}, "next")
    (live / "docs/new.md").write_text("someone's notes\n")
    assert update(live) == 2
    assert "would be overwritten" in capsys.readouterr().err
    assert (live / "docs/new.md").read_text() == "someone's notes\n"


def test_queue_code_asks_for_a_restart_and_a_differing_plan_is_reported(world, capsys) -> None:
    up, live = world["up"], world["live"]
    commit(up, {"tools/queue/qworker.py": "v2\n", "studies/s1/study.toml": "plan 2\n"}, "next")
    assert update(live) == 0
    out = capsys.readouterr().out
    assert "queue code changed" in out and "tools/queue/qworker.py" in out
    assert "differs from main" in out
    assert (world["runs"] / "study.toml").read_text() == "plan 1\n"


def test_up_to_date(world, capsys) -> None:
    assert update(world["live"]) == 0
    assert "up to date" in capsys.readouterr().out


# --links: tracked files behind study links (the author's choice, 2026-12-22)


def test_links_updates_an_old_version_and_adds_a_missing_file(world, capsys) -> None:
    up, live, runs = world["up"], world["live"], world["runs"]
    commit(up, {"studies/s1/study.toml": "plan 2\n", "studies/s1/gate.py": "gate\n"}, "next")
    assert update(live, "--links") == 0
    out = capsys.readouterr().out
    assert (runs / "study.toml").read_text() == "plan 2\n"
    assert (runs / "gate.py").read_text() == "gate\n"
    assert (runs / "data.h5").read_text() == "precious\n"  # untracked run data: untouched
    assert (live / "studies/s1").is_symlink()
    assert "2 tracked file(s), wrote 2 (1 added, 1 updated)" in out
    assert "differs from main" not in out and "missing behind the link" not in out


def test_links_catches_up_when_main_did_not_move(world, capsys) -> None:
    up, live, runs = world["up"], world["live"], world["runs"]
    commit(up, {"studies/s1/study.toml": "plan 2\n"}, "next")
    assert update(live) == 0  # without --links: reported, not written
    assert (runs / "study.toml").read_text() == "plan 1\n"
    capsys.readouterr()
    assert update(live, "--links") == 0
    out = capsys.readouterr().out
    assert out.startswith("up to date at")
    assert (runs / "study.toml").read_text() == "plan 2\n"
    assert update(live, "--links") == 0
    assert "wrote 0 (0 added, 0 updated)" in capsys.readouterr().out


def test_links_never_overwrites_a_file_changed_here(world, capsys) -> None:
    up, live, runs = world["up"], world["live"], world["runs"]
    (runs / "study.toml").write_text("plan 1, edited by hand\n")
    commit(up, {"studies/s1/study.toml": "plan 2\n"}, "next")
    assert update(live, "--links") == 0
    out = capsys.readouterr().out
    assert (runs / "study.toml").read_text() == "plan 1, edited by hand\n"
    assert "changed here" in out and "studies/s1/study.toml" in out


def test_links_dry_run_changes_nothing(world, capsys) -> None:
    up, live, runs = world["up"], world["live"], world["runs"]
    commit(up, {"studies/s1/study.toml": "plan 2\n", "studies/s1/gate.py": "gate\n"}, "next")
    head = run(live, "rev-parse", "HEAD")
    assert update(live, "--links", "--dry-run") == 0
    assert "would write 2 (1 added, 1 updated)" in capsys.readouterr().out
    assert run(live, "rev-parse", "HEAD") == head
    assert (runs / "study.toml").read_text() == "plan 1\n" and not (runs / "gate.py").exists()


def test_links_replace_by_rename_and_keep_the_executable_bit(world, capsys) -> None:
    up, live, runs = world["up"], world["live"], world["runs"]
    script = up / "studies/s1/run.sh"
    script.write_text("echo v1\n")
    script.chmod(0o755)
    run(up, "add", "studies/s1/run.sh")
    run(up, "commit", "-q", "-m", "script")
    assert update(live, "--links") == 0
    assert os.access(runs / "run.sh", os.X_OK)
    capsys.readouterr()
    with open(runs / "run.sh") as running:  # a job that is executing the script
        commit(up, {"studies/s1/run.sh": "echo v2\n"}, "script v2")
        assert run(up, "ls-tree", "HEAD", "studies/s1/run.sh").startswith("100755")
        assert update(live, "--links") == 0
        assert running.read() == "echo v1\n"  # the open copy is not changed under it
    assert (runs / "run.sh").read_text() == "echo v2\n"
    assert os.access(runs / "run.sh", os.X_OK)
    assert not [p for p in runs.iterdir() if p.name.startswith(".run.sh.")]  # no temporary left
    assert "1 updated" in capsys.readouterr().out
