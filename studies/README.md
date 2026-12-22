# Studies

A **study** answers one question with many simulations: a scan over temperatures, a parameter
tuning series, a convergence test. Every study has the same layout, so that months later each
run can be found and its origin is clear (ADR 0011).

- [CATALOG.md](CATALOG.md) lists all studies with their progress (generated).
- Each study's `INDEX.md` shows what is inside and how far it is (generated).
- The driver is `tools/study/ucmd_study.py`. A script that runs the engine itself ends with the
  shared completion check `tools/study/run_complete.py` (rule 6).

## Layout of one study

```
studies/
├── README.md                          this file
├── CATALOG.md                         one line per study (generated)
└── YYYY-MM-DD_<short-name>/           one question; the date it was planned
    ├── study.toml                     the plan: systems, conditions, protocol    (git)
    ├── README.md                      the question, the protocol, the caveats    (git)
    ├── INDEX.md, index.json           contents, progress, key numbers (generated)
    ├── systems/<system>/              each system once: recipe.toml (copy), built.ucsys,
    │                                  minimize.toml, minimized.ucsys, logs, status.json
    ├── runs/<system>/<condition>/     each run: run.toml, run.log, status.json, out/
    ├── views/<view>/…                 symbolic links into runs/, sorted another way
    └── logs/driver.log                what the driver did, with times
```

- **One run lives in exactly one place:** `runs/<system>/<condition>/`. Everything else points
  there.
- **`views/` holds only symbolic links**, for example `views/by-temperature/T20C/<system>`. They
  are rebuilt from scratch by every `status`. Deleting `views/` loses nothing.
- **`status.json`** in every system and run folder records the state (`pending`, `running`,
  `stopped`, `done`, `failed`), the engine version, seed, wall time, and a summary of the
  thermo table.
- **Run data on the Linux disk.** Since 2026-12-11 large output files on the NTFS data disk can
  become partly unreadable (kernel 7.3's `ntfs` driver; docs/STATUS.md). Move a study's folder to
  ext4 before its first run, and leave a symlink in `studies/`:

      tools/study/runs_on_ext4.sh --dry-run studies/<study>   # shows what it would do
      tools/study/runs_on_ext4.sh studies/<study>             # -> ~/ucmd-runs/<study>

  It refuses while a queue job of the study runs, verifies the copy, and keeps the original in
  `.study-originals/`. Paths in `study.toml` (`../<other study>/packages/…`) still count from
  `studies/<study>`. **The GPU worker must mount the target:** start it with
  `UCMD_OPENMM_MOUNTS=$HOME/ucmd-runs` (the systemd unit's drop-in sets it,
  `tools/queue/systemd/`), or the container cannot see the run's system package.
- **Provenance** is in the files themselves: `run.toml` is the exact input, and the engine
  writes versions, the resolved configuration and the package hash into its outputs.

## Rules

1. **New question, new study.** Do not add conditions to a finished study; copy its
   `study.toml` into a new folder instead.
2. **The plan is fixed once runs exist.** If `study.toml` changes the input of an existing run,
   the driver refuses that run rather than mix two protocols in one folder.
3. **Git holds the plans, not the data.** `study.toml` and `README.md` are committed; systems,
   runs, views, logs and the generated indexes stay local (`.gitignore`). When a study is
   finished, its conclusions go into a report under `docs/` or `<repo>/validation/`, with the
   numbers.
4. **Names:** systems are recipe names (`ec-emc_3-7w_1.0M`); conditions are short labels
   (`T-10C`, `T20C`). Exact values (e.g. 263.15 K) are in `run.toml` and `status.json`.
5. **Never edit inside `runs/` by hand.** Re-run with the driver. A run that must be repeated
   goes into a new study, or is deleted completely first.
6. **A script that runs the engine itself ends with the shared completion check.** Some studies
   cannot be a `study.toml` (a pinned engine, packages made per run, chains) and call `ucmd run`
   from a `run.sh` or a Python script. Such a script
   - writes the run's `run.toml` first, then skips a complete run:
     `python3 tools/study/run_complete.py RUN_DIR > /dev/null && exit 0`;
   - after `ucmd run`, exits with the check's code:
     `python3 tools/study/run_complete.py RUN_DIR --exit-status "$status"`. 0: complete; 3: stopped
     at the time limit, submit again; 1: failed. A Python script calls `run_complete.check(run, code)`;
   - does no step arithmetic of its own (no `steps - 1`, no second copy of `every`). The check reads
     both from `run.toml` and applies the engine's rule: rows at every multiple of `every` from 0
     to `steps`, the end step included, so the last row is at `steps // every * every`. It also
     checks the engine's exit status and that every trajectory group `run.toml` asks for is there
     (issue #117).

   The exit codes and what the person triaging does with them: `tools/queue/docs/agents.md`. A
   script that runs another program (plain OpenMM, a QM code) uses the same codes 0, 3 and 1.

   Decided 2026-12-22 by Claude Opus 5.5 (`claude-opus-5-5`) under PyProgMo's delegation of
   2026-12-21; open to overrule (issue #120).
   - **Why:** five scripts had five checks, and they were wrong in both directions. A run was
     recorded as done at step 575088 of 600000; there were seven false alarms; one check could
     never be true; a crash after the last row counted as done. One tested rule replaces them.
   - **Rejected:** a recommendation only (the copies drift apart again); a shell function to
     source (no tests, no trajectory check); moving these studies into the study driver (it cannot
     run a pinned engine or per-run packages yet, and queued jobs use it now).
   - **Scope:** new scripts. Scripts of queued or running jobs are not changed while they run.
   - **What would change it:** the study driver learning the same check and these protocols (then
     they become `study.toml`s), or the engine writing a spec'd record of completion that the
     check can read instead.
