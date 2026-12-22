#!/usr/bin/env python3
"""Bring the checkout the queue runs from up to date with origin/main, past study folders that are links.

    python3 tools/queue/update_checkout.py            # fetch, show the plan, apply it
    python3 tools/queue/update_checkout.py --dry-run  # only show the plan

Why not `git pull`: study folders that moved to the Linux disk are symlinks in this checkout
(tools/study/runs_on_ext4.sh), while main tracks them as folders. When main changes a file inside
such a folder, `git pull` refuses ("untracked working tree files would be overwritten") and changes
nothing. Removing the link to make the pull go through would cut running jobs off from their data.

What this does instead, only as a fast-forward:
  1. moves the branch and the index to the new commit (`git reset`, the files stay as they are);
  2. writes the files that changed, except those behind a link;
  3. deletes the files that main deleted, if unchanged here and not behind a link.
Files behind a link are listed, with whether the copy behind the link differs from main. They are
never written: a study's plan changes only while it has no runs (studies/README.md, rule 2), so
copying them is a decision for whoever owns the study.

It refuses, and changes nothing, if: the checkout is not on the branch; a tracked file is changed
here (someone is working in it); the new commit is not a fast-forward of the old; or a file to be
written exists here untracked with other content. It restarts nothing; when the queue's own code
changed, it says so (restart the server and workers at a quiet moment, docs/agents.md).
"""

from __future__ import annotations

import argparse
import os
import subprocess
import sys
import tempfile
from dataclasses import dataclass, field
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
# Code that the server and workers load once at start (a change needs their restart).
RESTART_PREFIXES = ("tools/queue/",)
RESTART_SUFFIXES = (".py", ".html")


class Refused(RuntimeError):
    pass


def git(repo: Path, *args: str, check: bool = True, env: dict | None = None) -> str:
    r = subprocess.run(
        ["git", "-C", str(repo), *args],
        capture_output=True, text=True, check=False, env=env,
    )  # fmt: skip
    if check and r.returncode != 0:
        raise Refused(f"git {' '.join(args)} failed: {r.stderr.strip() or r.stdout.strip()}")
    return r.stdout


def git_bytes(repo: Path, *args: str) -> bytes | None:
    r = subprocess.run(["git", "-C", str(repo), *args], capture_output=True, check=False)
    return r.stdout if r.returncode == 0 else None


def behind_link(repo: Path, path: str) -> str | None:
    """The leading folder of `path` that is a symlink in the working tree, if any."""
    parts = path.split("/")
    for i in range(1, len(parts)):
        prefix = "/".join(parts[:i])
        if (repo / prefix).is_symlink():
            return prefix
    return None


def status_entries(repo: Path) -> list[tuple[str, str]]:
    out = git(repo, "status", "--porcelain=v1", "-z", "--untracked-files=no")
    entries = []
    for rec in out.split("\0"):
        if rec:
            entries.append((rec[:2], rec[3:]))
    return entries


@dataclass
class Plan:
    old: str
    new: str
    write: list[str] = field(default_factory=list)
    delete: list[str] = field(default_factory=list)
    behind: list[tuple[str, str, str]] = field(default_factory=list)  # path, link, state
    restart: list[str] = field(default_factory=list)

    def empty(self) -> bool:
        return self.old == self.new


def make_plan(repo: Path, target: str, branch: str) -> Plan:
    current = git(repo, "branch", "--show-current").strip()
    if current != branch:
        raise Refused(f"the checkout is on {current or 'a detached HEAD'!r}, not on {branch!r}")
    # A tracked file changed here means someone is working in this checkout. The only accepted
    # entries are the files of linked study folders, which git sees as deleted.
    for code, path in status_entries(repo):
        if code == " D" and behind_link(repo, path):
            continue
        raise Refused(f"tracked file changed in the checkout: {code.strip()} {path}")
    old = git(repo, "rev-parse", "HEAD").strip()
    new = git(repo, "rev-parse", target).strip()
    plan = Plan(old, new)
    if old == new:
        return plan
    if (
        subprocess.run(
            ["git", "-C", str(repo), "merge-base", "--is-ancestor", old, new], check=False
        ).returncode
        != 0
    ):
        raise Refused(f"{target} ({new[:7]}) is not a fast-forward of HEAD ({old[:7]})")
    diff = git(repo, "diff", "--no-renames", "--name-status", "-z", old, new).split("\0")
    pairs = [(diff[i], diff[i + 1]) for i in range(0, len(diff) - 1, 2)]
    for kind, path in pairs:
        link = behind_link(repo, path)
        if link:
            here = repo / path
            want = git_bytes(repo, "show", f"{new}:{path}") if kind != "D" else None
            if kind == "D":
                state = "deleted on main" + (", still here" if here.exists() else "")
            elif not here.exists():
                state = "missing behind the link"
            elif here.read_bytes() == want:
                state = "same as main"
            else:
                state = "differs from main"
            plan.behind.append((path, link, state))
            continue
        if kind == "D":
            here = repo / path
            if here.exists() or here.is_symlink():
                if (
                    here.is_symlink()
                    or git_bytes(repo, "show", f"{old}:{path}") != here.read_bytes()
                ):
                    raise Refused(f"{path}: deleted on main but changed here")
                plan.delete.append(path)
        else:
            here = repo / path
            tracked_before = git_bytes(repo, "cat-file", "-e", f"{old}:{path}") is not None
            if not tracked_before and (here.exists() or here.is_symlink()):
                want = git_bytes(repo, "show", f"{new}:{path}")
                if here.is_symlink() or here.is_dir() or here.read_bytes() != want:
                    raise Refused(f"{path}: exists here untracked and would be overwritten")
            plan.write.append(path)
        if path.startswith(RESTART_PREFIXES) and path.endswith(RESTART_SUFFIXES):
            plan.restart.append(path)
    return plan


def apply(repo: Path, plan: Plan) -> None:
    git(repo, "reset", "-q", plan.new)  # branch and index; the working files stay
    try:
        write_files(repo, plan)
    except Refused:
        git(repo, "reset", "-q", plan.old)  # back to where it was; written files are main's anyway
        raise
    for path in plan.delete:
        (repo / path).unlink()
        parent = (repo / path).parent
        while parent != repo and parent.is_dir() and not any(parent.iterdir()):
            parent.rmdir()
            parent = parent.parent


def write_files(repo: Path, plan: Plan) -> None:
    if plan.write:
        with tempfile.NamedTemporaryFile("w", delete=False, suffix=".paths") as fh:
            fh.write("\0".join(plan.write) + "\0")
            listing = fh.name
        try:
            env = dict(os.environ, GIT_LITERAL_PATHSPECS="1")
            git(repo, "checkout", f"--pathspec-from-file={listing}", "--pathspec-file-nul", "--",
                env=env)  # fmt: skip
        finally:
            os.unlink(listing)


def report(plan: Plan, dry_run: bool) -> str:
    if plan.empty():
        return f"up to date at {plan.new[:7]}"
    head = "would write" if dry_run else "wrote"
    tail = "would delete" if dry_run else "deleted"
    lines = [
        f"{plan.old[:7]} -> {plan.new[:7]}: {head} {len(plan.write)}, {tail} {len(plan.delete)}"
    ]
    for p in plan.write:
        lines.append(f"  write   {p}")
    for p in plan.delete:
        lines.append(f"  delete  {p}")
    if plan.behind:
        lines.append(f"{len(plan.behind)} file(s) behind study links, not written:")
        for path, link, state in plan.behind:
            lines.append(f"  {state:24s} {path}   (link {link})")
    if plan.restart:
        lines.append(
            "queue code changed: restart the server and the workers at a quiet moment "
            "(tools/queue/docs/agents.md, 'Restarting the server'):"
        )
        lines += [f"  {p}" for p in plan.restart]
    return "\n".join(lines)


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--repo", type=Path, default=ROOT, help="the checkout (default: this one)")
    ap.add_argument("--remote", default="origin")
    ap.add_argument("--branch", default="main")
    ap.add_argument("--no-fetch", action="store_true", help="use the remote branch as fetched")
    ap.add_argument("-n", "--dry-run", action="store_true", help="show the plan, change nothing")
    a = ap.parse_args(argv)
    try:
        if not a.no_fetch:
            git(a.repo, "fetch", "-q", a.remote, a.branch)
        plan = make_plan(a.repo, f"{a.remote}/{a.branch}", a.branch)
        if not a.dry_run and not plan.empty():
            apply(a.repo, plan)
    except Refused as exc:
        print(f"refused, nothing changed: {exc}", file=sys.stderr)
        return 2
    print(report(plan, a.dry_run))
    return 0


if __name__ == "__main__":
    sys.exit(main())
