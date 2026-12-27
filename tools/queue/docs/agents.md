# Queue a compute job (for agents and people)

The queue decides when and where compute runs, so that two jobs never meet on one GPU and the
author can see the whole plan on the dashboard ({{SERVER_URL}}). **Do not start GPU work by hand:
submit a job.** A job is data (a study, or a command); the machine that takes it runs it with its
own tools.

*Not to be confused with* `docs/tasks.toml`: a *task* describes work for a person or agent to do;
a *job* is compute that a worker runs. A task may end in submitting jobs.

## Look first

    python3 tools/queue/ucmd_queue.py jobs          # what is queued and running
    python3 tools/queue/ucmd_queue.py state         # the dashboard state as JSON (resources, runs)
    python3 tools/queue/ucmd_queue.py preflight     # the build each open GPU job runs on, and whether it writes what it asks for (#117)

## Submit

    # all open runs of a study (it must exist with study.toml and its plan must be final)
    python3 tools/queue/ucmd_queue.py submit study 2026-11-25_my-study --needs gpu-hip-mixed --as <your session name>

    # only some runs of it
    python3 tools/queue/ucmd_queue.py submit study 2026-11-25_my-study --needs cpu --runs base_s1/T20C base_s2/T20C

    # one command (a validation script, an analysis): only workers that are set up to allow it run these
    python3 tools/queue/ucmd_queue.py submit command --needs gpu-hip-double --title "pressure check" -- \
        ucmd-engine-constraints/validation/openmm-pressure/run.sh studies/x/runs/y/T1/run.toml

Options: `--priority N` (larger goes first, default 0), `--first` (before everything queued; ask the
author, say why in `--note`), `--after JOB...` (start only after those are *done*; a failed
predecessor never releases the job), `--title`, `--note`. Commands run in the repository root.
Write the expected duration into the title of a command job that has no earlier twin ("… (about
6 h)", "~4 h", "up to 43 h"): the outlook in the dashboard's mails uses it.

`--needs` is the resource tag, never a machine: `gpu-hip-mixed` (OpenMM HIP, mixed precision),
`gpu-hip-double` (double precision, e.g. the water pressure work), `gpu-hip-mixed-pol` and `gpu-hip-double-pol` (HIP mixed or
double with the engine and bridge that run polarizable Drude packages, spec 0.2.0; see below), `cpu`, `cpu-light` (a short CPU job for the second
computer, so that it does not wait behind long `cpu` jobs). The dashboard (tab Queue)
lists which workers provide which tags.

### Polarizable (Drude) studies: `gpu-hip-double-pol`, `gpu-hip-mixed-pol`

`gpu-hip-mixed` keeps the engine its running studies started with. A study whose packages have Drude particles (builder
source `opls-pol`) needs ucmd-engine `main` from PR #5 on, which the GPU worker provides as `gpu-hip-double-pol` and
`gpu-hip-mixed-pol` (machine profiles `machine-gpu-{double,mixed}-pol-eb50e42.toml`; engine
`~/.cache/ucmd-pol-eb50e42/ucmd`; bridge in the worktree `ucmd-engine-pol-eb50e42`, all from ucmd-engine `eb50e42`). **Use double:** the
7036-atom R0 box fails the conformance energy in mixed precision (1.9·10⁻⁶ relative, limit 10⁻⁶; job `6d27`), and the
run stops before its first step. Double passes (1.9·10⁻⁷). Double is the rule for every Drude run until mixed is
admitted (#73, decided 2026-12-19; `docs/design/polarizability.md` §8).
**Drude NPT and the pressure tensor** need POL-D3p, which `eb50e42` has. The configuration was switched from `b3ad7b4` on
2026-12-19, and the GPU worker has it since its restart on 2026-12-21 (a worker reads its configuration only when it
starts). No job has run on the new build yet, so read the start check of the first one. `b3ad7b4` refuses the
tensor and runs the barostat without POL-D3p's check that every Drude particle moves with its core.
Its `study.toml` has `spec_version = "0.2.0"` and a `[run_template.drude]` table, and it starts from ready packages
(`[systems] packages`), because `ucmd minimize` refuses Drude packages. Example:
`studies/2026-12-12_pol-chain-smoke` (README there).

    python3 tools/queue/ucmd_queue.py submit study 2026-12-12_pol-chain-smoke --needs gpu-hip-double-pol --as <session>

### Velocities and forces in the trajectory: not on `gpu-hip-mixed` and `gpu-hip-double` yet (#117)

The bridge of a GPU run (the OpenMM backend) is the source tree next to the `ucmd-openmm` wrapper that the machine profile
names; the wrapper mounts it into the container. So the bridge follows the profile, not the `ucmd` binary.

| who | engine (`ucmd`) | bridge | `[output.trajectory] velocities`, `forces` |
|---|---|---|---|
| `gpu-hip-mixed` | `~/.cache/ucmd-scan/ucmd` (Rust as `c2cc427`) | worktree `ucmd-engine-scan`, `c2cc427` | **ignored without a warning**: exit 0, no group |
| `gpu-hip-double` | not pinned (the study driver's default) | `ucmd-engine-scan`, `c2cc427` | ignored, as above |
| `gpu-hip-mixed-pol`, `gpu-hip-double-pol` | `eb50e42` | `eb50e42` | written |
| command jobs with their own `machine.toml` (M1 control A1, job `ecbc`) | the main checkout's | the main checkout's | written |

`c2cc427` lacks ucmd-engine `2a4cc49` ("bridge: write trajectory velocities and forces"); `eb50e42` and `main` have it.
Until a tag moves, a study on these two tags that needs velocities or forces (T_com of ADR 0020, ΔT_half) gets them from a
separate run on a build that writes them, as `studies/2026-12-13_gruber-vc-nvt-Tscan-M1/chain/tcom_check.sh` does.

**The engine fix** (ucmd-engine PR #9): `ucmd` refuses an `.xyz` trajectory with velocities or forces, and the bridge refuses
every `[output]` key it does not write (`E_UNSUPPORTED`), so an older bridge behind a newer `ucmd` stops instead of dropping
the request. It is in ucmd-engine `main` since 2026-12-22 (`aecf2c0`); none of the configured builds has it yet. After a
run, the shared check `tools/study/run_complete.py` (#120) reports a requested group that is missing.

**Before a run, `ucmd_queue.py preflight`** lists every open job with the build its tag's profile runs (bridge folder and
commit, `ucmd`) and, for a study job, the optional outputs of its `[run_template.output]` and whether that bridge writes
them: `ok`, `AT RISK` (a bridge without an output list that lacks it: it may end with exit 0 and no data), `REFUSED` (a
bridge with ucmd-engine#9 that lacks it: the run stops before it starts) or `unknown`. A command job's script may choose
its own build (its own `machine.toml`), so preflight only says whether the script sets a machine profile; check those by
hand. Exit 1 if any study job is at risk or refused. `submit study` prints the same verdict as a warning and submits all the
same. It judges bridges from ucmd-engine#9 on by their own list (`OUTPUT_KEYS`), older ones by the commit that added the
output (`tools/queue/qbuilds.py`), and reads only this machine's `queue.toml`.

**The main checkout `ucmd-engine/` is a build too.** M1 control A1 (26 jobs) and job `ecbc` run its
`target/release/ucmd` (`d4aefdc`) with its bridge (`a91ed6b`), as they are when each run starts. A pull or a rebuild there
changes the build in the middle of A1 (7.5–12.8 GPU days, into January); `engine_commits.txt` in each run folder records the
checkout's commit, not the binary's. Leave `ucmd-engine/` alone until A1 has ended, or pin A1 to a worktree first (the
author's choice).

**Recommendation for the user (2026-12-22, Claude Opus 5.5, `claude-opus-5-5`; not decided):** move `gpu-hip-mixed` to
`eb50e42`, the build of the `-pol` tags, after the −20 °C run `81c0` has ended.
- *Why `eb50e42`:* it writes both groups for plain packages (CPU check below); it is pinned (a detached worktree and a
  cached binary, unlike the main checkout); the bridge suite passed on it (128 tests, 2026-12-19); the GPU worker has it
  for the `-pol` tags since 2026-12-21. The output code of `2a4cc49` has run on the GPU before: 45 HIP runs that asked
  for velocities or forces through other bridges with it hold them (trajectories checked 2026-12-22).
- *The model does not change:* on the 12,975-atom M1 package of `81c0` the Rust single point of the scan binary and of
  `eb50e42` agree bitwise (energy, every term, all forces). The two bridges build OpenMM systems with bitwise equal
  energy and forces (Reference platform, double). Both agree with the engine to 2.6·10⁻⁹. The integrators are the same.
  Every run starts with the conformance check against the engine, as before.
- *CPU check (20 steps of that package, OpenMM CPU platform, each build with its own bridge):* the scan build exits 0
  with no `velocity` or `force` group; `eb50e42` writes both (3 frames × 12,975 atoms).
- *Reproducibility:* the earlier M1 runs keep their build in their `run.log`. M1 control A1 does not use the tag's
  build. The T_com runs of the T scan already used another build than their production runs.
- *Why not now:* `81c0` is a study job on this tag. `eb50e42` refuses to continue a trajectory without the velocity
  series it is asked for, so `81c0` would stop at its next resume.
- *Rejected:* keeping the scan build (every new request for velocities is lost without a word); the main checkout
  (it moves with every pull); a new build from `main` with the engine fix (not merged yet; a later step, one change at
  a time).
- *What would change it:* a plain-package difference between the builds found later (then compare at the start of the
  next campaign), or the engine fix merged (then move every GPU tag to a build with it).
- `gpu-hip-double` has the same gap (its profile mounts `ucmd-engine-scan`) and the same remedy with a double-precision
  profile. No job uses it now.
- *2026-12-22, audit of the queue for #117:* the engine fix is merged (`aecf2c0`), the condition above. `aecf2c0` differs from
  `eb50e42` only by refusals: the output list, the `.xyz` check in `ucmd`, and a Drude barostat that scales core–Drude
  vectors (#75); no change to the model or the dynamics. No queued job runs on `gpu-hip-mixed`'s build once `81c0` has
  ended (`ecbc` and A1 set their own), so the move costs no GPU time and nothing waits for it. The choice is between
  `eb50e42` (ready now) and a pinned `aecf2c0` build (a release build and the bridge suite first, then one short GPU run).

**Moving a tag to another build (steps).** The worker reads `queue.toml` only when it starts, so a move takes effect at
its next start, and the next start may be a reboot. Edit only when no unfinished *study* job on that tag needs the old
build: a study job that continues on a bridge that writes velocities, without a velocity series in its trajectory, stops
at its resume.

1. `python3 tools/queue/ucmd_queue.py preflight`: no study job on the tag is running or queued (`81c0` is `done`).
2. `cp ~/.config/ucmd/queue.toml ~/.config/ucmd/queue.toml.bak-$(date +%Y%m%d)`.
3. In `[worker.tags.gpu-hip-mixed]` set `profile` and `ucmd` to the new build, for `eb50e42`:
   `profile = "~/.config/ucmd/machine-gpu-mixed-pol-eb50e42.toml"` and `ucmd = "~/.cache/ucmd-pol-eb50e42/ucmd"` (that
   profile is HIP mixed with the `eb50e42` bridge; nothing in it is specific to Drude packages). For `gpu-hip-double`,
   `machine-gpu-double-pol-eb50e42.toml` and the same `ucmd`.
4. Restart the GPU worker when it holds no job or a short one: `systemctl --user restart
   ucmd-queue-worker@workstation-gpu`. Its job goes back to the queue; a study job and the A1 jobs continue from their
   checkpoints, `ecbc` repeats its 1 ns run (30 min). The next job taken is the best ready one, not necessarily the same.
5. Check: `preflight` names the new bridge for the tag; the first study job's `run.log` starts with
   `ucmd 0.0.0 (eb50e42…): backend openmm via …/ucmd-engine-pol-eb50e42/…`.
6. Update the table above.

**The −20 °C run `81c0` (`studies/2026-12-16_gruber-vc-nvt-Tm20-long`), options for the user:** see that study's README.

**Runs that asked for velocities and got none** (through the `ucmd-engine-scan` bridge, the speed test excepted;
trajectories checked on 2026-12-22):

| study | runs | how T_com is covered |
|---|---|---|
| `2026-12-03_gruber-vc-nvt-25C`, `2026-12-04_gruber-vc-nvt-25C-b` | s1–s3 each (and a truncated, failed copy of s1) | separate runs, `2026-12-03_gruber-ecdmcemc-vc-25C/chain/tcom*` |
| `2026-12-13_gruber-vc-nvt-Tscan-M1` | T0, T45, Tm20 | separate 1 ns runs, `chain/tcom_check.sh` |
| `2026-12-16_gruber-vc-nvt-T0T45-b` | T0_s2, T0_s3, T45_s2, T45_s3 | not checked (its README) |
| `2026-12-16_gruber-vc-nvt-Tm20-long` | the 100 ns run (`81c0`, running; 52.4 of 100 ns on 2026-12-22) | job `ecbc` (option A) |
| `2026-12-03_soricel-speedtest` | its speed test (the second computer's own build) | not a result |

The ΔT_half runs that asked for forces (`2026-12-03_gruber-ecdmcemc-vc-25C/chain/dt`, `2026-12-12_gruber-vc-Tscan-M1/chain/dt`)
were rerun on another build and hold them.

## Rules

1. One GPU job at a time per GPU: the queue guarantees it only if everything goes through it.
   While a hand-written queue script (`gpu-queue*.sh`) is alive, the GPU worker waits for it.
2. One job per study at a time (the study driver has one lock per study).
3. Do not change `study.toml`, the recipes or the packages of a study once jobs are queued for it.
4. A job on this machine's studies writes into `studies/<study>/runs/...` exactly as a manual
   `ucmd_study.py run` would. Logs: `studies/<study>/logs/worker-<job>.log`, commands:
   `queue/logs/<job>.log`.
5. New physical parameters need the author (CLAUDE.md). Queueing is not approval.

## Watch, change, cancel

    python3 tools/queue/ucmd_queue.py jobs --all              # including finished ones
    python3 tools/queue/ucmd_queue.py priority JOB 5          # only queued jobs
    python3 tools/queue/ucmd_queue.py stop JOB                # checkpoint, then wait
    python3 tools/queue/ucmd_queue.py continue JOB
    python3 tools/queue/ucmd_queue.py cancel JOB              # ends for good (the dashboard's Kill)
    python3 tools/queue/ucmd_queue.py worker NAME --free      # its owner needs the computer
    python3 tools/queue/ucmd_queue.py worker NAME --use --threads 6

States: `queued` → `claimed`/`running` (a worker holds it; it sends a heartbeat every 15 s) →
`done` | `failed` | `cancelled`. A worker that stops answering for two minutes loses its job: it is
queued again (`requeued` counts) and continues from the last checkpoint, or it is `cancelled` if a cancel
was under way. A stopped or freed *command* job starts again from its beginning (only study jobs continue
from checkpoints). A job is released back to the queue when the machine is needed otherwise (the game
pause).

A stop (stop, cancel, free, a new thread count) reaches everything the job started: the worker runs
each job in a session of its own and waits until no process of that session is left. This includes
what moved to a process group of its own, like a command under coreutils `timeout`. A process that
started a new session (`setsid`, like the container reaper of `ucmd-openmm-docker.sh`) has left the
job on purpose and is not signalled.

**Restarting the server** (a new `dashboard.html`, a changed config): on a machine where it runs as a
systemd user unit (`systemctl --user is-active ucmd-queue-server`, see [autostart.md](autostart.md)),
`systemctl --user restart ucmd-queue-server`. Do not start a second copy by hand. Otherwise stop it
and start it again in one go, `kill PID; python3 tools/queue/ucmd_queue.py serve`. The workers keep
their jobs if the server is back within two minutes. Do not free the workers for it: that stops their
jobs.

**Updating the checkout the server runs from:** `python3 tools/queue/update_checkout.py` (`--dry-run` shows
the plan), not `git pull`. Study folders on the Linux disk are links in that checkout, and `git pull`
refuses as soon as main changes a file inside one. Never remove or move a link to make a pull go through:
running jobs reach their data through it. The script fast-forwards past the links, lists the plan files
behind them that differ from main, and says when the queue's code changed, which needs the restart above.
`--links` (the author's choice, 2026-12-22) also writes the tracked files behind the links that are missing
or hold a version main once had; a file changed there is listed and left alone. It writes each file by
rename, so a script a running job executes keeps its old copy. Use it on the live checkout after each
update: `python3 tools/queue/update_checkout.py --links`.

## Failed jobs: look, then decide

A job that fails goes by itself onto a list of its own (dashboard: *Failed, to look at*) and stays
there until somebody has decided. Nothing is requeued automatically.

    python3 tools/queue/ucmd_queue.py failed          # each one with its log, and what it blocks

1. Read the whole log, not only its end, and look at the output files. A failed job may be complete
   (a wrong check in its script); a job that is *done* is not your subject here.
2. Look whether it is known: `docs/tasks.toml`, the open issues, a later job with the same command.
3. Decide, with the cause in `--note`:

Decisions:

    ucmd_queue.py triage JOB ok      --note "..."     # the output is complete; waiting jobs may start
    ucmd_queue.py triage JOB requeue --note "..."     # an outside cause that is gone (reboot, disk, GPU hang)
    ucmd_queue.py triage JOB requeue --by-job NEW --note "..."   # you submitted NEW with other settings
    ucmd_queue.py triage JOB issue   --issue URL --note "..."    # a real error in code or method
    ucmd_queue.py triage JOB close   --note "..."     # not needed any more, or done elsewhere

- **Requeue** only if you can name what is different this time. The same job can run three times at
  most. Jobs that waited for the failed one then wait for the new one.
- **Issue:** for an error that a rerun cannot cure. Search for an existing one first. The repository is
  public: no paths of this machine, no names, no unpublished results. Give the job id, the cause, the
  lines of the log that show it, and how to reproduce it.
- Do not change physical parameters, tolerances or criteria to make a job pass; ask the author. The
  same holds for more memory or threads than the computer has to spare while other jobs run.

### Exit codes of study scripts

The queue gives no exit code a meaning of its own: a command job is *done* with 0 and *failed* with
anything else. (Exit 3 of a *worker* process, [autostart.md](autostart.md), is about a second copy
of a worker, not about a job.) A study script that runs the engine itself (a `run.sh`) ends with the
shared check `tools/study/run_complete.py` and exits with its code (issue #120; studies/README.md):

| Exit | Meaning | What the person triaging does |
|---|---|---|
| 0 | complete: the engine exited 0, and every thermo row, trajectory frame and requested group is there | nothing: the job is *done* |
| 3 | not complete, continue: stopped at the script's time limit (`timeout`) or by SIGTERM, with a checkpoint | see below |
| 1 | failed: an engine error (also after the last row), exit 0 with an output short, a stop before the first checkpoint, a SIGKILL, an output that run.toml asks for and the engine did not write (#117), an unreadable output | as for every failed job |
| 2 | refused to start (an argument, a dirty engine tree, a missing input) or no readable run.toml | fix the cause, then requeue |

**Exit 3 means "continue", not an error, and it is not 0**, so that the queue does not record an
unfinished run as done (V-1 `emc_s1a` was *done* at step 575088 of 600000). Its job lands on
*Failed, to look at*:

1. The last line of its log says `not complete, continue` and gives the last thermo row. Compare it
   with the previous attempt of the same run (its log): the run must have moved on. If it did not,
   it is not a time limit but a hang or an error: `issue`.
2. `ucmd_queue.py triage JOB requeue --note "exit 3: time limit at step N of M, continues from its
   checkpoint"`. The copy continues from the checkpoint; jobs that waited for this one wait for the
   copy.
3. `requeue` makes at most three attempts of one job, a limit meant for failures. A run that moves
   on may need more slices: when `requeue` refuses, submit the same command again yourself and
   record it with `triage JOB requeue --by-job NEW --note "..."`.

A chain of identical jobs linked with `--after` no longer moves on by itself after exit 3: a failed
predecessor releases nothing. For a run that should go through unattended, give the script a time
limit longer than the run (`LIMIT_S=0` disables `timeout`), or accept one triage per slice.

Other scripts may give 3 another meaning: the C0 gate (`studies/2026-12-12_pol-c0-neat-r0/gate.py`)
exits 3 for "inconclusive, or a run that is not healthy", which is not a reason to requeue. Read the
header of the job's script first.

## From another computer

On a machine that is not the server, put this in `~/.config/ucmd/queue.toml` and use the same
commands (they go over HTTP with the token). Only **study** jobs can be submitted this way;
command jobs are refused over the network:

    [client]
    server = "{{SERVER_URL}}"
    token = "<the LAN token>"

Without `[client]` the commands write into this machine's spool (`queue/`), which only the server's
workers read.

**A computer that is somebody's own** (a worker set to share it): its user comes first. Do not take
"freed" off a worker you did not free, and do not raise its threads without being asked.
