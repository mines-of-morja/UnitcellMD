#!/usr/bin/env bash
# Pause the compute queue on this machine, e.g. before a reboot.
#
# For each local worker (the [[worker]] names in ~/.config/ucmd/queue.toml) it sets "freed":
# no new job is started, and the running job
#   - GPU and study jobs: is stopped gracefully (checkpoint) and returned to the queue;
#   - CPU command jobs (Psi4, analysis): is frozen in place (processes suspended, container
#     `docker pause`d). The CPU is free at once; memory stays in use; on unpause the job goes on
#     where it was. Psi4 has no checkpoint, so a stop would throw its calculation away. Then it waits for the next heartbeat and for the jobs to be released, and prints
# a summary. Run it yourself in a console:
#
#     ./usersrc/pause_queue.sh
#
# Exit code 0: paused and nothing of this machine is still running.
# Exit code 1: something did not confirm; the printed lines say what.

set -u

REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd -P)"
QUEUE="$REPO/tools/queue/ucmd_queue.py"
SPOOL="$REPO/queue"
WAIT_S="${PAUSE_WAIT_S:-300}"   # how long to wait for the jobs to be released

cd "$REPO" || exit 1

say() { printf '%s\n' "$*"; }

say "== pause_queue: $(date '+%Y-%m-%d %H:%M:%S') on $(hostname)"

# 1. local workers from the machine config
WORKERS="$(python3 -c '
import pathlib, tomllib
p = pathlib.Path.home() / ".config/ucmd/queue.toml"
cfg = tomllib.loads(p.read_text())
print(" ".join(w["name"] for w in cfg.get("worker", [])))
')" || { say "FAIL: could not read ~/.config/ucmd/queue.toml"; exit 1; }

if [ -z "$WORKERS" ]; then
    say "FAIL: no [[worker]] entries in ~/.config/ucmd/queue.toml"
    exit 1
fi
say "local workers: $WORKERS"

# 2. is the server (dashboard and HTTP API) running? Workers learn "freed" from it.
if pgrep -f "ucmd_queue.py serve" >/dev/null; then
    say "server: running"
else
    say "WARNING: the queue server is not running. The request is written, but a running"
    say "         worker only sees it when the server is up. Nothing can be running now."
fi

# 3. free each local worker
FAILED=0
for w in $WORKERS; do
    if out="$(python3 "$QUEUE" worker "$w" --free 2>&1)"; then
        say "requested pause: $out"
    else
        say "FAIL: worker $w: $out"
        FAILED=1
    fi
done
if [ "$FAILED" -ne 0 ]; then
    say "FAIL: not all workers could be paused. Nothing was waited for."
    exit 1
fi

# 4. wait for the heartbeat (about 15 s) and for the jobs to be released
export SPOOL WORKERS WAIT_S
python3 - <<'PY'
import json, os, pathlib, sys, time

spool = pathlib.Path(os.environ["SPOOL"])
workers = os.environ["WORKERS"].split()
deadline = time.time() + float(os.environ["WAIT_S"])
last = None


def control_ok(name):
    f = spool / "workers" / f"{name}.json"
    try:
        return json.loads(f.read_text()).get("paused") is True
    except (OSError, ValueError):
        return False


def held_jobs():
    """(still running, frozen in place) jobs of this machine's workers."""
    out, frozen = [], []
    for f in sorted((spool / "jobs").glob("*.json")):
        try:
            j = json.loads(f.read_text())
        except (OSError, ValueError):
            continue
        if j.get("state") in ("running", "claimed") and j.get("claimed_by") in workers:
            line = f"{j.get('id')} on {j.get('claimed_by')}: {j.get('title', '')[:70]}"
            if (j.get("progress") or {}).get("frozen"):
                frozen.append(line)
            else:
                out.append(line)
    return out, frozen


while True:
    flags = {w: control_ok(w) for w in workers}
    held, frozen = held_jobs()
    status = (tuple(sorted(flags.items())), tuple(held), tuple(frozen))
    if status != last:
        for w in workers:
            print(f"  {w}: pause {'confirmed' if flags[w] else 'not yet written'}")
        print(f"  jobs still held by this machine: {len(held)}")
        for h in held:
            print(f"    - {h}")
        if frozen:
            print(f"  jobs frozen in place (CPU free, memory still in use): {len(frozen)}")
            for h in frozen:
                print(f"    - {h}")
        last = status
    if all(flags.values()) and not held:
        print("OK: all local workers are paused and no job of this machine is running.")
        if frozen:
            print("   Frozen jobs continue where they are on unpause and lose nothing. A reboot ends")
            print("   them: they go back to the queue by themselves and start their current")
            print("   calculation again (scripts that skip finished points lose only that one).")
        sys.exit(0)
    if time.time() > deadline:
        print("FAIL: after the wait, not everything is paused/released:")
        for w in workers:
            if not flags[w]:
                print(f"  - {w}: pause not confirmed")
        for h in held:
            print(f"  - still held: {h}")
        print("Check the worker processes (pgrep -af 'ucmd_queue.py work') before rebooting.")
        sys.exit(1)
    time.sleep(3)
PY
rc=$?

if [ "$rc" -eq 0 ]; then
    say ""
    say "Paused. GPU and study jobs are back in the queue (they continue from their checkpoints);"
    say "CPU command jobs, if any, are frozen in place (see above)."
    say "Continue with:  ./usersrc/unpause_queue.sh  (also after a reboot)"
else
    say ""
    say "NOT confirmed. Do not reboot yet; see the lines above."
fi
exit "$rc"
