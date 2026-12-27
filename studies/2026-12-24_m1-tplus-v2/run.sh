#!/usr/bin/env bash
# The job of this study (README, "Running it"); works from any directory.
#     bash studies/2026-12-24_m1-tplus-v2/run.sh [arguments of tplus.py]
# First every input is read to its last byte, because the data disk has held files that open but give an I/O error
# in the middle (docs/STATUS.md, #79). Only then does tplus.py run.
#
#   UCMD_ANALYSIS_PYTHON   Python of the ucmd-analysis venv; default ucmd-analysis/.venv/bin/python of this checkout
#   UCMD_STUDIES           the studies/ folder with the run data, if it is not this checkout's (a worktree has none)
#   UCMD_RUNS_DIR          run folders on the Linux disk; default ~/ucmd-runs
# Exit: 0 result written; 1 a check failed; 2 not started (a missing or unreadable input, an existing result).
set -euo pipefail
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
root="$(cd "$here/../.." && pwd)" # through the shell: the study folder may be a link to the Linux disk
py=${UCMD_ANALYSIS_PYTHON:-$root/ucmd-analysis/.venv/bin/python}
command -v "$py" > /dev/null || { echo "no Python at $py (set UCMD_ANALYSIS_PYTHON)" >&2; exit 2; }
export HDF5_USE_FILE_LOCKING=FALSE

files="$("$py" "$here/tplus.py" --inputs "$@")" || exit 2
bad=0
while IFS= read -r file; do
    sha256sum -- "$file" || { echo "cannot be read to the end: $file" >&2; bad=1; }
done <<< "$files"
[ "$bad" = 0 ] || exit 2

exec "$py" "$here/tplus.py" "$@"
