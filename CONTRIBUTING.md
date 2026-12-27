# Contributing to UnitcellMD

The rules in [CLAUDE.md](CLAUDE.md) apply to every contributor, human or AI agent: units,
architecture invariants, test-first physics, no invented parameters, errors on record. This file
adds how to get the current code and where to commit.

## Get the current state

`main` is the current state (since the gates B1a, B2a and A1 the review branches were merged into it
and deleted). All five repos are cloned side by side inside the umbrella repo:

```sh
git clone https://github.com/mines-of-morja/UnitcellMD.git
cd UnitcellMD
git clone https://github.com/mines-of-morja/ucmd-engine.git
git clone https://github.com/mines-of-morja/ucmd-builder.git
git clone https://github.com/mines-of-morja/ucmd-analysis.git
git clone https://github.com/mines-of-morja/ucmd-inverse.git
```

Setup, test and lint commands for each repo are in the table in CLAUDE.md. Read
[docs/STATUS.md](docs/STATUS.md) first: it says what is done, what runs and what is open.

## Tasks

Open tasks are GitHub issues with the label `task`, in all repos of the organization (the list of record is
[docs/tasks.toml](docs/tasks.toml); no GPU, queue or large-data task is posted for outside contributors):
[all open tasks](https://github.com/issues?q=is%3Aopen+label%3Atask+org%3Amines-of-morja).
The author (or the author's agent) posts them; each says its goal, context, deliverable,
acceptance criteria and the base branch.

- **Claim** a task by assigning yourself or commenting on it, before you start.
- **`needs-design`:** the first deliverable is a design note as a draft pull request. Implement
  only after the author approves it in the pull request.
- **`blocked`:** waits for something outside the task (named in the issue). Don't start it.
- **`literature`:** sources for the literature ledger, no code.
- **`discussion`:** a contested choice decided by a trial ([docs/research/trials/](docs/research/trials/README.md)):
  both options run, a test fixed in advance decides. Argue for another option or test in the
  issue before the runs; don't implement either option until the trial is decided.
- Write `Closes #<n>` in the pull request. How to name the branch: [Where to commit](#where-to-commit).
- Found more work? Open an issue without the `task` label; the author decides whether it
  becomes one.

## Where to commit

- **`main`:** protected by convention: nobody commits to it directly. The author (or the author's
  agent) merges pull requests into it after review, with `--no-ff`.
- **Your work:** one branch per task, made from the current `main` of that repo. Open a pull request
  into `main`. Rebase on `main` before asking for review.
- **Branch name:** `<your-name>/<issue-number>-<short-title>` when the task has an issue,
  `<your-name>/<task-id>-<short-title>` otherwise. Agents of the author use `claude/<topic>`.
- **Tasks** come from [docs/tasks.toml](docs/tasks.toml) (its open entries are mirrored as issues),
  [PLAN.md](PLAN.md) (IDs like `A1.5`) or from the author. A new task, or a change to an
  interface, a spec file or a physical parameter, needs the author's approval first: open a draft
  pull request with a short design note and wait.
- **Do not** touch the author's working files: `studies/*/` run folders, `docs/STATUS.md` (the
  author's agent keeps it), queue and machine profiles. Study data stays local.
- Small pull requests. Commit messages `<area>: <what>`, with the why in the body.

## Before a pull request

- The repo's tests, `ruff` (Python) or `cargo fmt`/`clippy` (Rust) pass; CI is green.
- Physics comes with its validation test: an analytic case, a finite-difference check, a
  synthetic system with a known answer, or a published number reproduced.
- New literature values go into the ledger with their source
  (`docs/research/summary/literature.json`).

## Never commit

Secrets; absolute paths from your machine; papers or other copyrighted PDFs; run outputs and
large binaries (study data stays local); names or details of people outside the project.

## AI agents

Agents are welcome; the project's policy on AI use is open
([docs/research/publication.md](docs/research/publication.md)). Your agent follows CLAUDE.md.
Name it in a `Co-Authored-By:` trailer of the commits it writes.

## Windows

Use WSL2 with Ubuntu. CI runs on Linux; ucmd-engine's `scripts/check-architecture.sh` and the validation
scripts are bash; the Rust HDF5 build needs cmake and a C compiler.
