#!/usr/bin/env bash
# C0 stage 2: the start packages. The last frame of each stage-1 run (NPT, 10 ns), scaled isotropically to the
# mean volume of its last 5 ns (README §3.1, §4). Only atom positions are scaled: the package holds no Drude
# positions, and the run relaxes them before its first step. Idempotent. Run from the workspace root:
#     bash studies/2026-12-12_pol-c0-neat-r0-nvt/make_packages.sh
set -euo pipefail
src=studies/2026-12-12_pol-c0-neat-r0/runs
out=studies/2026-12-12_pol-c0-neat-r0-nvt/packages
py=${UCMD_ANALYSIS_PYTHON:-ucmd-analysis/.venv/bin/python}
export HDF5_USE_FILE_LOCKING=FALSE
mkdir -p "$out"
# EC has two temperatures, hence two volumes: the 25 C package gets its own name (README §9, Q2)
for run in ec_200/T20C ec_200/T25C emc_200/T25C dmc_200/T25C; do
    if ! grep -q '"state": "done"' "$src/$run/status.json" 2>/dev/null; then
        echo "$src/$run: not done" >&2
        exit 1
    fi
    case $run in
        ec_200/T25C) pkg="$out/ec_200_T25C.ucsys" ;;
        *) pkg="$out/${run%%/*}.ucsys" ;;
    esac
    if [ -d "$pkg" ]; then
        echo "$pkg exists, kept"
        continue
    fi
    "$py" tools/study/package_from_run.py "$src/$run" "$pkg" --average-ps 5000
done
