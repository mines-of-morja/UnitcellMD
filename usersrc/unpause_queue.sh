#!/usr/bin/env bash
# Continue the compute queue on this machine, e.g. after a reboot.
#
# 1. Checks that the workspace (the queue spool) is there.
# 2. Lets each local worker take jobs again ("in use by the queue").
# 3. Starts the queue server and the local workers if they are not running (after a reboot
#    they are not), the same way they were started by hand: logs go to queue/logs/.
# 4. Waits for the next heartbeat and prints the state of each worker.
# Run it yourself in a console:
#
#     ./usersrc/unpause_queue.sh
#
# Exit code 0: the queue is running and no worker is paused.
# Exit code 1: something did not come up; the printed lines say what.

set -u

REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd -P)"
QUEUE="$REPO/tools/queue/ucmd_queue.py"
SPOOL="$REPO/queue"
LOGS="$SPOOL/logs"
PORT="${UCMD_QUEUE_PORT:-8765}"

say() { printf '%s\n' "$*"; }

say "== unpause_queue: $(date '+%Y-%m-%d %H:%M:%S') on $(hostname)"

# 1. the workspace must be there (after a reboot the data disk may not be mounted)
if [ ! -d "$SPOOL/jobs" ] || [ ! -w "$SPOOL" ]; then
    say "FAIL: the queue folder $SPOOL is missing or not writable."
    say "      Is the data disk mounted? (see the memory note: ntfs3 at /media/molin/Volume2;"
    say "      after a crash: ~/Schreibtisch/Hardwarecheck/fix_data_disks.sh)"
    exit 1
fi

# 2. local workers from the machine config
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

cd "$REPO" || exit 1
mkdir -p "$LOGS"

# 3a. let the workers take jobs again (spool; the server and workers read it)
FAILED=0
for w in $WORKERS; do
    if out="$(python3 "$QUEUE" worker "$w" --use 2>&1)"; then
        say "set in use: $out"
    else
        say "FAIL: worker $w: $out"
        FAILED=1
    fi
done
[ "$FAILED" -eq 0 ] || { say "FAIL: could not set the workers in use."; exit 1; }

# 3b. the server
if pgrep -f "ucmd_queue.py serve" >/dev/null; then
    say "server: already running"
else
    setsid nohup python3 "$QUEUE" serve >>"$LOGS/server.out" 2>&1 </dev/null &
    say "server: started (log: $LOGS/server.out)"
fi

# wait until the server answers
export PORT
python3 - <<'PY' || { say "FAIL: the queue server does not answer on port $PORT (see $LOGS/server.out)"; exit 1; }
import os, sys, time, urllib.request
url = f"http://127.0.0.1:{os.environ['PORT']}/"
deadline = time.time() + 30
while time.time() < deadline:
    try:
        urllib.request.urlopen(url, timeout=3).read(1)
        print(f"server answers on {url}")
        sys.exit(0)
    except Exception:
        time.sleep(1)
sys.exit(1)
PY

# 3c. the workers
for w in $WORKERS; do
    if pgrep -f "ucmd_queue.py work --worker $w\$" >/dev/null; then
        say "worker $w: already running"
    else
        setsid nohup python3 "$QUEUE" work --worker "$w" >>"$LOGS/$w.out" 2>&1 </dev/null &
        say "worker $w: started (log: $LOGS/$w.out)"
    fi
done

# 4. wait for the heartbeat and check each worker
export SPOOL WORKERS
python3 - <<'PY'
import json, os, pathlib, subprocess, sys, time

spool = pathlib.Path(os.environ["SPOOL"])
workers = os.environ["WORKERS"].split()
deadline = time.time() + 60
ok = False
while time.time() < deadline:
    states = {}
    for w in workers:
        try:
            paused = json.loads((spool / "workers" / f"{w}.json").read_text()).get("paused")
        except (OSError, ValueError):
            paused = None
        alive = subprocess.run(
            ["pgrep", "-f", f"ucmd_queue.py work --worker {w}$"], capture_output=True
        ).returncode == 0
        states[w] = (paused, alive)
    if all(p is False and a for p, a in states.values()):
        ok = True
        break
    time.sleep(3)

print("workers after the start:")
for w in workers:
    paused, alive = states[w]
    print(f"  {w}: {'running' if alive else 'NOT RUNNING'}, "
          f"{'paused' if paused else 'in use by the queue' if paused is False else 'state unknown'}")
if ok:
    print("OK: the queue is running again on this machine.")
    print("    Dashboard: http://127.0.0.1:8765")
    sys.exit(0)
print("FAIL: not all workers are running and in use. See the logs in queue/logs/.")
sys.exit(1)
PY
rc=$?
exit "$rc"
