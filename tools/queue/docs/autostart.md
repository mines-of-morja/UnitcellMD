# Start the queue at boot (systemd user units)

This page is for the machine that runs the server. The decision and the reasons are in
`docs/design/queue.md` §6, item 4. The units are in `tools/queue/systemd/`:

| Unit | Runs | Waits for |
|---|---|---|
| `ucmd-queue-server` | `ucmd_queue.py serve` (dashboard and job API) | the workspace on a writable mount |
| `ucmd-queue-worker@<name>` | `ucmd_queue.py work --worker <name>`, one per `[[worker]]` of `~/.config/ucmd/queue.toml` | the same, and the Docker daemon if `UCMD_WAIT_DOCKER=1`; starts after the server |

A machine may add its own units next to them, for example a GPU telemetry and hang guard. Those
are not in the repository.

## What protects the data

- **The disk.** `ucmd-wait-workspace.sh` checks every 5 s, for up to 15 min, that
  `tools/queue/ucmd_queue.py` exists under `UCMD_WORKSPACE` and that the mount holding it is `rw`.
  If the disk is missing, mounted read-only (for example a dirty NTFS volume under `ntfs3`) or
  needs a repair, nothing starts. After 15 min the unit fails and systemd tries again every
  minute (`Restart=on-failure`, no start limit) until the disk is fixed.
- **Copies started by hand.**
  - A unit refuses to start while the same process runs outside systemd (`pgrep`).
  - Since 2026-12-17 every worker also takes a lock per worker name (`<spool>/locks/worker-<name>.lock`).
    A second process for the same name, whether a unit or started by hand, exits with code 3.
  - A bare `ucmd_queue.py work` serves the first `[[worker]]` of the config, so it counts as that
    worker.
- **Stopping.** `systemctl --user stop` (and a shutdown) sends one SIGTERM to the worker only. Its
  study job checkpoints and goes back to the queue, and a command job gets its SIGTERM.
- **What it does not check.**
  - A disk that mounts `rw` after a crash is used as it is. On kernel 7.x that is every crash
    (see the machine's disk notes). Run output lives on the Linux disk
    (`tools/study/runs_on_ext4.sh`), so on the data disk the queue writes only its spool, logs and
    study index files.
  - The user manager is killed 2 min after a shutdown starts (`user@.service`,
    `TimeoutStopSec=120s`). A worker gets 240 s itself, so at a reboot its job may be cut short.
    The engine then writes its emergency checkpoint, and the server queues the job again after
    the boot.

## Install (once)

1. Copy the units and the wait script:

       mkdir -p ~/.config/systemd/user
       cp tools/queue/systemd/*.service tools/queue/systemd/*.sh ~/.config/systemd/user/

2. Name the workspace in one drop-in per unit. Machine paths go here, never in the repository.
   `~/.config/systemd/user/ucmd-queue-server.service.d/local.conf` and
   `~/.config/systemd/user/ucmd-queue-worker@.service.d/local.conf` both contain:

       [Service]
       Environment=UCMD_WORKSPACE=/path/to/UnitcellMD

3. For a GPU worker, add a drop-in under that worker's own name. Give it another file name than
   `local.conf`, or it replaces the template's drop-in.
   `~/.config/systemd/user/ucmd-queue-worker@<gpu-worker>.service.d/gpu.conf`:

       [Service]
       Environment=UCMD_WAIT_DOCKER=1
       # if studies link to another disk (tools/study/runs_on_ext4.sh):
       Environment=UCMD_OPENMM_MOUNTS=/home/<you>/ucmd-runs
       # if the machine has a GPU guard unit:
       # [Unit]
       # Wants=<guard>.service
       # After=<guard>.service

4. Start the units at boot, not only at login:

       loginctl enable-linger "$USER"

5. Enable them:

       systemctl --user daemon-reload
       systemctl --user enable ucmd-queue-server ucmd-queue-worker@<cpu-worker> ucmd-queue-worker@<gpu-worker>

   `enable` starts nothing now. Starting the units while the hand-started copies run is refused.
   To switch over, stop those copies, which checkpoints their jobs, then run
   `systemctl --user start ucmd-queue-server ucmd-queue-worker@<cpu-worker> ucmd-queue-worker@<gpu-worker>`.

## After a change in `tools/queue/systemd/` (an update of the repository)

    cp tools/queue/systemd/*.service tools/queue/systemd/*.sh ~/.config/systemd/user/
    systemctl --user daemon-reload

The running processes keep the old files until they restart. If the code of the worker changed,
restart at a quiet moment. The job checkpoints and continues:
`systemctl --user restart ucmd-queue-worker@<name>`.

## Check

    systemctl --user is-enabled ucmd-queue-server ucmd-queue-worker@<cpu-worker> ucmd-queue-worker@<gpu-worker>
    systemctl --user status 'ucmd-*'          # "activating (start-pre)" = waiting for the disk or Docker
    journalctl --user -b -u ucmd-queue-server -u 'ucmd-queue-worker@*'
    loginctl show-user "$USER" -p Linger      # Linger=yes
    systemctl --user cat ucmd-queue-worker@<gpu-worker>   # the drop-ins are shown last

The dashboard shows both workers online within a minute of the boot (tab Queue).

## Day to day

- **Restart the server** (new `dashboard.html`, changed config): `systemctl --user restart ucmd-queue-server`.
  Workers keep their jobs if it is back within two minutes. Do not start a second server by hand.
- **Restart or stop a worker:** `systemctl --user restart|stop ucmd-queue-worker@<name>`. Use the
  dashboard's *Free this computer* when only the GPU must be free for a while.
- **A boot without the queue** (maintenance, a test kernel, a check of the disk or the GPU after a
  crash): before the reboot,

      systemctl --user disable ucmd-queue-server ucmd-queue-worker@<cpu-worker> ucmd-queue-worker@<gpu-worker>

  Afterwards, `enable --now` with the same names starts them again.

## Undo (back to starting by hand)

    systemctl --user disable --now ucmd-queue-server ucmd-queue-worker@<cpu-worker> ucmd-queue-worker@<gpu-worker>

`--now` also stops them gracefully. Then start the server and the workers by hand as before
(`python3 tools/queue/ucmd_queue.py serve`, `... work --worker <name>`).
