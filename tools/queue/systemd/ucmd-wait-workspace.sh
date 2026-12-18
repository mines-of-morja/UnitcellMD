#!/bin/sh
# ExecStartPre of the queue units: wait until $UCMD_WORKSPACE is on a writable mount.
# The data disk mounts late (fstab `nofail`), read-only after some crashes, or not at all when it
# needs a repair (see the machine's disk notes); then nothing of the queue may start. Waits up to
# UCMD_WAIT_S seconds (default 900), then fails (the unit retries after RestartSec).
# Optional: UCMD_WAIT_DOCKER=1 also waits for the Docker daemon (GPU workers).
ws="${UCMD_WORKSPACE:?UCMD_WORKSPACE is not set}"
left="${UCMD_WAIT_S:-900}"
while :; do
  if [ -f "$ws/tools/queue/ucmd_queue.py" ] \
      && findmnt -no OPTIONS --target "$ws" | tr ',' '\n' | grep -qx rw; then
    # bounded: a hung Docker daemon must not hold the unit in its start phase
    if [ "${UCMD_WAIT_DOCKER:-0}" != 1 ] || timeout 20 docker info > /dev/null 2>&1; then
      exit 0
    fi
  fi
  if [ "$left" -le 0 ]; then
    echo "ucmd-wait-workspace: $ws is not on a writable mount (or Docker is down); not starting" >&2
    exit 1
  fi
  sleep 5
  left=$((left - 5))
done
