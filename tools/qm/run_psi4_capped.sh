#!/usr/bin/env bash
# run_psi4.sh with Psi4's memory limited to what the machine has free when the job starts.
#
#     bash tools/qm/run_psi4_capped.sh CAP_GB FLOOR_GB SCRIPT.py ARGS...
#
# The script gets `--memory "<N> GB"` appended (argparse takes the last value), with
# N = min(CAP_GB, MemAvailable - reserve), in whole GB. For scripts that accept --memory (all of tools/qm).
# - reserve: UCMD_PSI4_RESERVE_GB, default 3 GB, for Psi4's overhead above its own limit and the desktop.
# - If N < FLOOR_GB the job waits and looks again every 5 min, for at most UCMD_PSI4_WAIT_MIN minutes
#   (default 720: an unattended queue cannot requeue a failed job), then exits 1 without starting Psi4.
# Psi4's algorithms adapt to the limit (DF integrals go to disk), so a smaller limit costs time, not results.
set -euo pipefail
[ $# -ge 3 ] || { echo "usage: $0 CAP_GB FLOOR_GB SCRIPT [ARGS...]" >&2; exit 2; }
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cap=$1 floor=$2
shift 2
reserve=${UCMD_PSI4_RESERVE_GB:-3}
wait_max=${UCMD_PSI4_WAIT_MIN:-720}
waited=0
while :; do
    avail_kb=$(awk '/^MemAvailable:/ {print $2}' /proc/meminfo)
    gb=$((avail_kb / 1048576 - reserve))
    ((gb > cap)) && gb=$cap
    ((gb >= floor)) && break
    if ((waited >= wait_max)); then
        echo "run_psi4_capped: only $((avail_kb / 1048576)) GB available after ${waited} min" \
            "(need ${floor} GB + ${reserve} GB reserve); Psi4 not started" >&2
        exit 1
    fi
    echo "run_psi4_capped: $((avail_kb / 1048576)) GB available, waiting 5 min ($(date -Is))" >&2
    sleep 300
    waited=$((waited + 5))
done
echo "run_psi4_capped: Psi4 memory ${gb} GB ($((avail_kb / 1048576)) GB available, cap ${cap}, $(date -Is))" >&2
exec bash "$here/run_psi4.sh" "$@" --memory "${gb} GB"
