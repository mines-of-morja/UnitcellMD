# Queue and dashboard — what runs, what waits, what comes next

- **Status:** draft 2026-11-24, written at the author's request ("a queuing system to optimize the
  usage … a lightweight dashboard to see what is in the queue, what is currently running and what
  should be computed next … later maybe larger clusters or another computer to send side tasks").
  **Built 2026-11-25: step 1 (dashboard), step 2 (spool, scheduler, CLI) and step 3 in its first form
  (workers on the LAN with the studies folder mounted, §8). Step 4 (SLURM) waits.** The open
  questions of §6 are answered with defaults (§8); the author may overrule them. Direction given 2026-11-24: this workstation becomes the **server**, and clients on the
  same local network take tasks from it (§1a). This is outside the PLAN.md phase order (it prepares A2.2, `ucmd-launch`), done at the
  author's explicit request.
- **Why:** today "the queue" is a set of hand-written shell scripts (`gpu-queue3.sh` … `11.sh`)
  that wait for each other with `pgrep`, plus the study driver's own run order, plus a pause when
  the author starts a game. Nothing shows the whole picture; on 2026-11-24 a validation job and a
  queued scan met on the one GPU because the scripts do not know about ad-hoc jobs.

## 1. Model (the same for every step)

Three nouns, all file-based, none tied to a scheduler (ADR 0002):

| Noun | Is | Where its state lives today |
|---|---|---|
| **Job** | one unit of work: a run (`runs/<system>/<T>/`), a whole study, or a command | `status.json` per run (ADR 0011); study `index.json` |
| **Resource** | something that can do a job: `gpu0`, `cpu`, later `node-b:gpu0`, a SLURM partition | profile (`~/.config/ucmd/machine-*.toml`), telemetry file, `docker ps` |
| **Node** | one machine that has resources and jobs and answers `GET /api/state` | the dashboard process on that machine |

A job needs a resource *kind* (`gpu-hip-mixed`, `cpu`), never a host. A node that runs the
dashboard agent publishes its state as one JSON document (§3). The dashboard of the workstation
shows its own node and any number of remote nodes (fetched from their `/api/state`). Inputs stay
location-independent (ADR 0002.4): a job is a package plus `run.toml`; a remote node gets it by
copy (`rsync`/`scp`) and returns the output folder, so a remote node needs no shared file system.

## 1a. Server and clients (direction of 2026-11-24)

- **Server** = this workstation. It owns the job list, the studies and the results, and serves the
  dashboard. **Client** (worker) = any machine on the LAN that runs one small program,
  `ucmd-queue work --server URL`.
- **Pull, not push.** The client calls the server, never the other way round: it registers
  (name, cores, GPU kind, engine version and git hash, free disk), sends a heartbeat every ~15 s,
  asks "a job for me?", and the server hands out the best job whose `needs` the client meets. A
  client that is switched off simply stops appearing; its job goes back to *pending* after a missed
  heartbeat timeout and continues from its last checkpoint if one was uploaded. No firewall rules or
  SSH access to the clients are needed; the server needs one open port in the LAN.
- **A job is data, never a command.** `kind = run`: a package, a `run.toml`, an optional checkpoint;
  other kinds (`build`, `minimize`, `analyze`) are fixed verbs. The client runs only its own
  locally installed `ucmd`/`ucmd-build` on that data, with paths from its own machine profile. The
  server cannot make a client execute arbitrary shell. (Corrected 2026-11-27: a token holder could
  submit *command* jobs for workers that allow them, which is program execution. The API now refuses
  command jobs; they are written to the spool on the server machine only.)
- **Transfer:** the client downloads the package and `run.toml` over HTTP, runs, uploads
  `thermo.tsv` and the checkpoint periodically and the trajectory at the end (resumable, streamed;
  trajectories are hundreds of MB). The server stores the result exactly where a local run
  would put it (`runs/<system>/<T>/out/`), so the study layout (ADR 0011) does not change.
- **Trust:** one shared secret per LAN in the machine profile (`Authorization: Bearer`), the server
  binds to the LAN address only when a secret is set (without one it stays on 127.0.0.1), no
  internet exposure, TLS left to the network (WireGuard/SSH tunnel if ever needed).
- **Reproducibility:** every output already records tool version and git hash (invariant 9). A job
  may pin an engine hash; clients with another build are skipped. Bitwise identity across different
  CPUs is not promised (invariant 8 is per machine), so replicas of one study should preferably run
  on one machine type; the dashboard shows where each run ran.
- **The local scheduler and the clients use the same code path.** The workstation's own GPU and CPU
  are two clients that happen to live on the server (`work --server http://127.0.0.1`). Then
  there is one way to start work, not a local and a remote one.

## 2. Steps

1. **Read-only dashboard (built).** Collects the state of this machine from files and processes,
   shows it in one page, serves JSON. Changes nothing, starts nothing.
2. **Spool and scheduler (needs approval).** A `queue/` folder of job files (`id`, `kind`,
   `needs`, `priority`, `after`, `state`) and one small scheduler process that starts the
   highest-priority job whose resource is free, respects the game pause, and replaces the
   hand-written queue scripts. Submitting = writing a file (`ucmd-queue submit …`), cancelling =
   `ucmd-queue stop` (graceful: checkpoint, as the study driver does today). The study driver
   remains the thing that runs one study; the scheduler decides which study/run goes to which
   resource and when.
3. **Clients on the LAN (needs approval).** The server API (`register`, `heartbeat`, `claim`,
   `progress`, `upload`, `finish`; JSON over HTTP, token) and the `work` program of §1a. The
   dashboard shows every client as a resource with its heartbeat, the job it holds and its ETA;
   the `[[remote]]` list of step 1 is then not needed.
4. **Cluster executor (needs approval, A2.2).** `slurm` executor in `ucmd-launch` that turns a job
   into `sbatch`; the dashboard reads `squeue`. Scheduler-specific code stays in that layer.

   **Decided 2026-11-28 by agent decisions under the author's delegation: deferred.**
   - Reason: no cluster account exists, and the cluster was deferred on 2026-11-11 (ADR 0002).
     A2.2 has not started, and a SLURM executor could not be tested anywhere.
   - The queue's job model is file-based and has no host, so nothing built now blocks it.
   - What would change it: an account on a cluster (e.g. through the JMU contact), and a study
     that needs more than the workstation and soricel give. Then A2.2 starts with its own design.

## 3. The state document (step 1, `GET /api/state`, schema 1)

```
{ "schema": 1, "node": "workstation", "time": "…Z",
  "resources": [ {name, kind, state: busy|idle|paused|unknown, detail, telemetry{…}, holders[…]} ],
  "running":   [ {study, run, step, steps, fraction, ps_per_h, eta_s, state, driver_pid, orphan} ],
  "queues":    [ {name, pid, state: active|waiting, description, studies[…]} ],
  "next":      [ {rank, study, run, why} ],
  "studies":   [ {name, question, counts{}, total, driver_pid, scheduled_by[…], unscheduled} ],
  "events":    [ last lines of the resume log ] }
```

- *running* comes from `status.json` + the driver's `logs/driver.pid` (before 2026-12-21: `driver.pid`
  in the study folder; both are read) + the last row of `thermo.tsv`.
  A run whose `status.json` says `running` but whose driver is gone is reported as **orphaned**.
- *next* is rule-based until step 2 gives jobs a priority: the remaining runs of the running
  study in plan order, then the waiting queue scripts in number order. Studies with open runs
  that nothing will start are listed as **not scheduled**, never in *next*.
- ETA = progress over the last ~10 minutes of polls; not shown during the first minute.

## 4. Files

- `tools/queue/ucmd_queue.py` (standard library only, Python ≥ 3.11), `dashboard.html`,
  `test_ucmd_queue.py`, `queue.example.toml`.
- Machine-specific settings (telemetry file, queue-script folder, the process whose presence
  pauses the GPU, remote nodes) in `~/.config/ucmd/queue.toml`, never in the repo.
- Run: `python3 tools/queue/ucmd_queue.py serve [--port 8765]`, then open `http://127.0.0.1:8765`.
  `state` prints the JSON once. Binds to 127.0.0.1; no request starts, stops or writes anything.

## 5. Acceptance tests (step 1)

- Fixture studies with pending, running, orphaned, done runs give the expected `running`,
  `next` and `studies` entries; progress and fraction from a fixture `thermo.tsv`.
- A missing telemetry file, no docker, no config, an unreadable `status.json`: the page still
  renders, the fault is reported in the document (`errors`), never replaced by zeros.
- A remote node that does not answer shows as unreachable; the local node is unaffected.
- No request path writes or executes anything (test: `POST` is refused).

## 6. Open questions for the author

1. **Priority:** who sets it? Proposal: `priority` in the job file (default: submit order), the
   author overrides in the dashboard later; urgent = `ucmd-queue submit --first`.
2. **Ad-hoc jobs** (a 5-min validation) while a long scan runs: wait, or preempt the scan (it stops
   gracefully and resumes from its checkpoint, as with the game pause)? Proposal: wait unless the
   job says `--preempt`.
3. **The clients:** how many, which operating systems (Linux assumed), which hardware (CPU only?
   GPU of which kind?), and can each build or copy `ucmd` and the bridge image? Large outputs:
   is the LAN wired (1 Gbit)? Step 3 waits for this.
5. **Always on?** Should the server run as a systemd user service started at login, and should
   clients be allowed to take work while someone uses the client machine (a `nice`-level and a
   "pause when busy" rule like the game pause)?
4. **Where it lives:** `tools/queue/` now; moves into `ucmd-launch` when A2.2 starts (ADR 0002.3).

**Decided 2026-11-28 by agent decisions under the author's delegation: the §8 defaults are
confirmed, and questions 3 and 5 now have answers.**

1. **Priority:**
   - an integer in the job, set at submit; `priority` changes it; `--first` for urgent work;
   - the author overrides by CLI or HTTP. Page buttons for this are not needed.
   - Reason: it works, and an agent can see and explain each job's place.
2. **No automatic preemption:**
   - cancel and the game pause stay;
   - the per-job `stop`/`continue` of §9 is the manual preemption: the author holds the
     running job, and it resumes from its checkpoint.
   - Reason: a preempted GPU job costs a restart of the bridge and of the identity tracker.
     Only a person can judge that the urgent job is worth it.
3. **Clients:** now known.
   - One client, `soricel-pc`: 6 threads, WSL2 Linux, a GTX 1660 SUPER (CUDA), on the LAN.
   - The first form (`studies/` mounted over SSH) stays for this client only, behind the
     limits of §10.
   - Every further client uses the copy-based form (§10 item 2), which is not built yet.
4. **Always on: no.** The server and workers stay started by hand. The systemd user units stay
   examples.
   - Reason: after a crash the workstation's data disk needs a manual check and remount before
     anything writes to it. A service started at login could write into the wrong mount. The
     GPU also needs a look after a hang.
   - What would change it: a data disk that mounts reliably on its own. Then install the server
     unit, and later the CPU worker; the GPU worker comes last.
   - **2026-12-12:** the data disk now mounts on its own (fstab helper of 2026-12-11), and the
     hand-started server and workers died in two reboots on 2026-12-11. The units in
     `tools/queue/systemd/` were made safe to install for this case and are installed on the
     workstation (enabled for the next boot, together with the GPU telemetry guard): nothing
     starts before the workspace is on a writable mount (`ucmd-wait-workspace.sh`), a GPU worker
     also waits for Docker, and a unit refuses to start while a hand-started copy of the same
     process runs. The author decides whether this stays (`systemctl --user disable …` undoes it).
   - **Decided (PyProgMo and Claude Opus 5.5, `claude-opus-5-5`, 2026-12-19), #78: always on, yes.** The author adopted
     the recommendation of 2026-12-17. The server and
     both workstation workers start at boot as systemd user units. The units ship in
     `tools/queue/systemd/`, and the setup is in `tools/queue/docs/autostart.md`. This reverses the
     2026-11-28 "no".
     - **Why:**
       - The queue had to be restarted by hand after each of three reboots on 2026-12-11, and the
         GPU sat idle in between.
       - The first boot with the installed units shows they work. On 2026-12-16 at 15:34 the server,
         both workers and the GPU guard were up within 5 s, the GPU worker after waiting for Docker.
         The workers took jobs the next morning, and nothing was started by hand.
       - The 2026-11-28 reason is mostly gone. The disk mounts by UUID at a fixed path (fstab
         helper), and a read-only or missing mount keeps every unit waiting. New run output goes to
         the Linux disk (`runs_on_ext4.sh`), so a disk in doubt holds only the spool, logs and
         index files.
     - **Fixed with it (2026-12-17):**
       - A bare `ucmd_queue.py work`, which serves the first `[[worker]]` and on the workstation
         that is the GPU worker, was not seen by the unit's "started by hand" check. Two GPU workers
         could have run.
       - Each worker now also holds a lock per name, which catches the other order (a copy started
         by hand while the unit runs).
       - The Docker probe of the wait script is bounded to 20 s.
     - **Not covered, accepted:**
       - After a crash on kernel 7.x the NTFS disk mounts `rw` without a check, and the queue
         starts on it.
       - At a reboot the user manager is killed after 2 min, so a slow checkpoint may be cut. The
         engine then writes its emergency checkpoint, and the job is queued again.
       - The GPU after a hang is watched by the machine's telemetry and hang guard, not by the
         queue.
       - For a boot where the queue must stay off (maintenance, kernel 6.12 for the file rescue of
         #79), disable the units before the reboot (autostart.md).
     - **What would change it:** a crash on which the queue wrote into a damaged or wrong mount, or
       a second GPU job started by a duplicate worker. Then go back to "by hand" with
       `systemctl --user disable --now …`.
5. **Clients while their owner works:** yes, at `nice` 10, with *Free this computer* and the
   thread control of §9.

What would change these: a second person submitting jobs (then priorities need an owner), or a
client that is often away (then heartbeat timeouts and copy-based results matter more).

## 7. Tasks (added 2026-11-24 at the author's request)

`docs/tasks.toml` lists work that no queue will start by itself, for people and agents to take
(goal, acceptance, what it waits for). The dashboard shows it read-only as `tasks` in the state
document; claiming is an edit of the file. It is not the spool of step 2: a task is a description,
never a command, and nothing is started from it. Tasks for outside contributors stay GitHub issues
(CONTRIBUTING.md).

## 8. What is built (2026-11-25) and what is not

- **Spool** (`qjobs.py`): `queue/jobs/<id>.json`, one `flock`, atomic writes. States `queued →
  claimed/running → done | failed | cancelled`; priority (larger first, then submit order),
  `--first`, `--after` (needs *done*), one study job per study at a time, silent worker (two
  minutes without heartbeat) → job back to `queued` with its place, release on pause.
- **Server** (`qserver.py`, in `ucmd_queue.py serve`): page and state as before; `/api/jobs`,
  `claim`, `heartbeat`, `finish`, `release`, `cancel`, `priority`. GET: this machine without token,
  others with; POST: token and `application/json` always; without a token configured every POST
  is refused and the server will not listen beyond 127.0.0.1. Docs for the tabs are served from
  `tools/queue/docs/`.
- **Worker** (`qworker.py`, `ucmd_queue.py work`): pull model of §1a. Job kinds: `study` (this
  clone's study driver, `--only` the named runs, machine profile and engine per resource tag from
  the worker's own config) and `command` (an argv list, only if the worker config allows it).
  Local guard before taking a job (a container of the GPU image, a live hand-written queue
  script), pause process (the game): graceful stop and release. Cancel: graceful stop, reported
  `cancelled`.
- **Clients** (first form): the client mounts the server's `studies/` folder over its own clone's
  and the driver writes there, so no transfer protocol exists yet. **Not built:** copy-based
  clients (package and checkpoint down, results up) for machines without a shared folder; pinning
  an engine hash per job; per-job profile choice beyond the resource tag; HTTP upload of results;
  submit and cancel buttons in the page (the page only shows; the CLI and HTTP API change things).
- **Answers used for §6 until the author says otherwise:** priority = integer in the job, set at
  submit, changed with `priority`; no preemption except cancel and the game pause (an urgent job
  waits for the running one, or the author cancels it); second computer unknown, the client setup
  is written for a Linux machine with SSH to the server; the server and workers are started by
  hand, with example systemd user units in `tools/queue/systemd/` that nothing installs (as of
  2026-11-25; for the units since 2026-12-12 see §6 item 4).
- **Known limits:** a worker that dies leaves its study driver running (it holds the study lock;
  the next worker removes a stale lock file only after the server has requeued the job, so check
  for a leftover driver); `command` jobs trust whoever has the token, so enable `allow_command`
  only on machines you trust; a job cannot be edited, only cancelled and resubmitted.

## 9. Stop, continue, kill, and sharing a computer (author's request, 2026-11-27)

A worker may run on somebody's own computer: "if she needs it I must free it, but as long as she
does not, it can even be fully used". Therefore:

- **Per job:** `stop` (graceful, checkpoint; the job waits, `held`), `continue`, kill (= cancel).
- **Per worker** (kept in `queue/workers/<name>.json`, set over `/api/workers/<name>/control`):
  `paused` ("freed": the job is released to the queue, nothing new is claimed) and `threads`
  (written into a copy of the job's machine profile; a running job is released and continues with
  the new count). Workers learn both from the answers to hello, claim and heartbeat, so within one
  heartbeat (15 s) and only while they can reach the server.
- **In the page:** buttons in the tab Queue; the page asks for the token once and keeps it in the
  browser. Everyone with the token can do everything; there are no per-user rights.
- **Not covered:** the share of the GPU, memory, and anything outside the worker's job (WSL itself);
  an owner without access to the server stops the worker process.

## 9a. Mails about finished jobs (author's request, 2026-12-20)

For the holidays: a mail per finished job with two PDFs, the job report and an outlook of how long
each computer stays busy. User page: `tools/queue/docs/notifications.md` (tab Notifications).

- **Where:** `qreport.py` (PDFs and estimates, pure functions) and `qnotify.py` (what is due, the
  mail). A thread of the server reads the spool every 20 s; workers and jobs know nothing of it.
- **State:** `queue/notify.json` (address, switch, ids already mailed). A job counts as reported only
  after the mail server took the mail, so an outage or a restart loses none.
- **API:** `GET`/`POST /api/notifications`, `POST /api/notifications/test`; the usual token rules.
- **The mail password** is only in `~/.config/ucmd/smtp.toml` (mode 600), written by `ucmd_queue.py
  notify setup`; it never passes through the page or the API.
- **Not covered:** a mail when the computer, the server or a worker dies (nothing is left to send it).

## 9b. Failed jobs get a list of their own (author's request, 2026-12-20)

A failed job without a decision (`triage` in its record) is on the list *Failed, to look at*. An agent
or a person reads the log and decides: `ok` (the output is complete), `requeue`, `issue` or `close`;
the guide is in `tools/queue/docs/agents.md`.

- **The list is not a folder:** it is every job with state `failed` and no `triage`, so it cannot
  disagree with the spool, and the workers need no change.
- **Nothing is requeued automatically.** A requeue is a new job (`retry_of`, `attempt`), three attempts
  at most; the failed record and its log stay.
- **Jobs that wait for the failed one:** `ok` releases them, `requeue` makes them wait for the new job,
  `issue` and `close` leave them blocked.
- **Only on the server machine** (CLI on the spool); there is no HTTP call for it, since a requeue
  starts a command. Not built: an agent that is started by a failure.

## 9c. A pause freezes CPU command jobs instead of stopping them (author's request, 2026-12-21)

Psi4 has no checkpoint: a stopped SAPT2+(3)δMP2 point (hours) started again from zero. Now a pause
(*Free this computer*, `usersrc/pause_queue.sh`, the game pause) **freezes** a command job on a CPU
tag where it is, and unpausing lets it go on.

- **How:** SIGSTOP to the job's process group, then `docker pause` for the containers labelled
  `ucmd.queue.job=<job id>` (`tools/qm/run_psi4.sh` sets the label from `UCMD_QUEUE_JOB`, which the
  worker puts into a command job's environment). Thaw in the reverse order.
- **What it costs:** nothing of the work; the job's memory stays in use while frozen (14–20 GB for a
  SAPT2+(3)δMP2 dimer). The job stays `running` and keeps its heartbeat; its `progress` says
  `{"frozen": why, "since": …}`.
- **Unchanged:** study jobs and GPU tags still stop with a checkpoint (a suspended GPU job would keep
  the device memory). Cancel, hold and a changed thread count thaw the job first, then stop it.
  A tag can choose with `on_pause = "freeze"` or `"stop"` in the worker config.
- **Reboot:** a reboot ends a frozen job; the server requeues it after two minutes without heartbeat.
  Scripts that write each finished point and skip it on a rerun lose only the current point.
- **Not covered:** containers started without the label (another wrapper, or a job started before
  2026-12-21) are not paused, only their client process; such a job keeps its CPU while frozen.

## 10. Clients that are not fully trusted, and clients over the Internet (open; author's question 2026-11-27)

Today a client is trusted completely. Its SSH key gives SFTP without a folder limit (read and write of
the whole account), and even limited to `studies/` it could change plans and scripts that this machine
runs later. The shared token lets any holder stop, kill and submit study jobs.

Proposal, in this order:

1. **Now, for the LAN client:** run its `sftp-server` in a sandbox (`bwrap` in the key's forced
   command) that shows `studies/` only, read-only except the result folders. Not built or tried.
2. **Before any other client:** no file system access at all. The client downloads a job bundle
   (package, `run.toml`, checkpoint) and uploads the results; the server accepts only the files of
   that job, with size limits. One token per client, limited to claiming its tags and reporting its
   own jobs; the author's token stays here. No client runs scripts from the server: study jobs only.
3. **Over the Internet:** only through a VPN (WireGuard or Tailscale); never an open port.
4. **Trusting results:** repeat a sample of each client's runs here. CPU runs are bit-identical
   across machines (ADR 0010; shown for `soricel-pc`), so the check is exact; GPU results can only
   be checked statistically. Provenance records which computer ran what.

**Decided 2026-11-28 by agent decisions under the author's delegation: the proposal, in this
order** ([ADR 0019](../decisions/0019-queue-client-trust.md)). The steps outside the repo are
the author's; they are listed in `docs/decisions/delegated-2026-11-28.md` §2.

1. **Now: the token and soricel's key.** These two steps close the largest hole today: one
   client key that reads and writes the whole account, including `~/.ssh` and the queue token.
   - Rotate the queue token, because it appeared in an agent's tool output once.
   - Limit soricel's key to `restrict`, `from="<its LAN address>"`, and a forced command that
     runs `sftp-server` inside `bwrap` (installed: bubblewrap 0.12).
   - The sandbox shows only `studies/`, read and write. The study driver writes more than the
     result folders: `index.json`, `INDEX.md`, `views/`, lock files and `studies/CATALOG.md`.
     A finer read-only split would therefore need binds per study, fixed when the share is
     mounted, which is fragile.
   - The integrity check of step 2 covers what the plain sandbox leaves open.
   - Checked by the author from soricel before use:
     - a listing of the home folder fails;
     - the mount of `studies/` works;
     - the queue test job runs again.
2. **Next: code in `tools/queue`, test-first, by an agent session.**
   - **(a) Integrity guard.** Before the workstation runs a script or an analysis of a study
     that a client wrote into, the guard runs `git status --porcelain` on that study.
     - Any tracked file that changed blocks the run.
     - So does any untracked file outside `runs/` and the generated index files (a planted
       `json.py` next to `analyze.py` would be imported).
   - **(b) One token per client.** The token names the client.
     - A client token may claim jobs for its tags, report on its own jobs, and free or throttle
       only its own worker. It may not submit, cancel, reprioritise or control others.
     - The author's token stays on the workstation.
   - Reason: these are the two holes that remain after step 1.
3. **Before any further client, and before any client the author does not control:** the
   copy-based form of item 2 above.
   - The client gets no file-system access; it downloads job bundles and uploads results.
   - The server accepts only that job's files, with size limits, and only study jobs.
   - soricel moves to it as well once it exists.
4. **Over the Internet:** only through a VPN (WireGuard or Tailscale), never an open port.
5. **Repeats of client results.**
   - **CPU:** for each study a client runs, the workstation repeats a prefix of one run (its
     first checkpoint interval, or at most 10⁴ steps) and compares `thermo.tsv` byte for byte.
     A mismatch quarantines that client's results until it is explained.
   - **GPU:** client results enter a production set only if one replica of the same study,
     or a matched short run, is repeated on the workstation. It must agree by the criteria of
     ADR 0012 §3. Exploration runs need no repeat.
   - Reason: the CPU check is exact and cheap; the GPU check costs one replica in four.

What would change it: a client the author does not control, or one outside the LAN (then step 3
comes before any job), or a failed repeat (then that client stops until the cause is known).

