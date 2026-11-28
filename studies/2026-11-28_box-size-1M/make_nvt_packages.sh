#!/usr/bin/env bash
# V-2: the NVT start packages of one size from the ends of its NPT runs (README, protocol). Idempotent: an existing
# package is kept, an unfinished NPT run stops the script. Run from the workspace root:
#     bash studies/2026-11-28_box-size-1M/make_nvt_packages.sh 2x      # or 8x
set -euo pipefail
size=${1:?usage: make_nvt_packages.sh 2x|8x}
case "$size" in 2x|8x) ;; *) echo "size must be 2x or 8x" >&2; exit 2 ;; esac
npt=studies/2026-11-28_box-size-1M/runs
out=studies/2026-11-28_box-size-1M-nvt$size/packages
py=ucmd-analysis/.venv/bin/python
export HDF5_USE_FILE_LOCKING=FALSE
mkdir -p "$out"
for run in "$npt"/m1_${size}_s*/T20C; do
    name=$(basename "$(dirname "$run")")
    if ! grep -q '"state": "done"' "$run/status.json" 2>/dev/null; then
        echo "$run: not done" >&2
        exit 1
    fi
    if [ -d "$out/$name.ucsys" ]; then
        echo "$out/$name.ucsys exists, kept"
        continue
    fi
    "$py" tools/study/package_from_run.py "$run" "$out/$name.ucsys" --average-ps 1000
done
