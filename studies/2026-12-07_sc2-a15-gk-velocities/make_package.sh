#!/usr/bin/env bash
# SC-2 / A1.5 Q2: the start package. The last frame of V-2's 1x NVT run s1 (10 ns at the model's NPT volume,
# 20 C; the arm (a) run of trial T3), with that run's cell. Velocities are not copied; both segments generate the
# same Maxwell-Boltzmann velocities from one seed (run.sh). Idempotent. Run from the workspace root:
#     bash studies/2026-12-07_sc2-a15-gk-velocities/make_package.sh
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
run=studies/2026-11-28_box-size-1M-nvt1x/runs/m1_1x_s1/T20C
pkg="$HERE/packages/m1_1x_s1_end.ucsys"
py=ucmd-analysis/.venv/bin/python
export HDF5_USE_FILE_LOCKING=FALSE
if ! grep -q '"state": "done"' "$run/status.json" 2>/dev/null; then
    echo "$run: not done (run from the workspace root)" >&2
    exit 1
fi
mkdir -p "$HERE/packages"
if [ -d "$pkg" ]; then
    echo "$pkg exists, kept"
    exit 0
fi
# NVT: the volume is constant, so the volume average of package_from_run.py changes nothing
"$py" tools/study/package_from_run.py "$run" "$pkg"
