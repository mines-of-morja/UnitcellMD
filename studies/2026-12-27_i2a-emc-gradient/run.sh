#!/usr/bin/env bash
# The analysis job of this study (README, "Running it"); works from any directory. Needs the nine gas runs of study.toml.
#     run.sh            the job
#     run.sh liquids    only read SC-7's three liquid runs to their last byte: do this before the gas job, not after it
#   UCMD_ANALYSIS_PYTHON, UCMD_ORACLE_PYTHON   the two venvs; default ucmd-analysis/.venv and tools/oracle/.venv
#   UCMD_STUDIES, UCMD_RUNS_DIR                where the run data are; default studies/ here, then ~/ucmd-runs
#   I2A_WORK                                   intermediate files; default ~/ucmd-runs/2026-12-27_i2a-emc-gradient-work
# Exit: 0 result written; 1 a check failed; 2 not started (a missing or unreadable input, an existing result).
set -euo pipefail
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
root="$(cd "$here/../.." && pwd)" # through the shell: the study folder may be a link to the Linux disk
analysis=${UCMD_ANALYSIS_PYTHON:-$root/ucmd-analysis/.venv/bin/python}
oracle=${UCMD_ORACLE_PYTHON:-$root/tools/oracle/.venv/bin/python}
work=${I2A_WORK:-$HOME/ucmd-runs/2026-12-27_i2a-emc-gradient-work}
for py in "$analysis" "$oracle"; do
    command -v "$py" > /dev/null || { echo "no Python at $py" >&2; exit 2; }
done
phase=${1:-all}
[ "$phase" = liquids ] || [ ! -e "$here/result/gradient.json" ] || { echo "result/gradient.json exists; move it away first" >&2; exit 2; }
export HDF5_USE_FILE_LOCKING=FALSE
export OPENMM_CPU_THREADS=${OPENMM_CPU_THREADS:-4} # the cost in the README was measured with 4

files="$("$analysis" "$here/gradient.py" inputs --phase "$phase")" || exit 2
bad=0
while IFS= read -r file; do # the data disk has held files that open but fail in the middle (docs/STATUS.md, #79)
    sha256sum -- "$file" || { echo "cannot be read to the end: $file" >&2; bad=1; }
done <<< "$files"
[ "$bad" = 0 ] || exit 2
[ "$phase" != liquids ] || { echo "the liquid runs are readable"; exit 0; }

"$analysis" "$here/gradient.py" extract --work "$work"
"$oracle" "$here/gradient.py" energies --work "$work"
"$analysis" "$here/gradient.py" slopes --work "$work"
