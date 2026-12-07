#!/usr/bin/env bash
# Trial T3, arm (b): the start packages. The last frame of each arm (a) run (V-2 1x NVT at the model's NPT volume),
# scaled isotropically to the measured density 1.1817 g/cm³ (Landesfeind 2019 Eq. S1 printed, 1 M, 20 °C;
# docs/research/landesfeind-density). Idempotent. Run from the workspace root:
#     bash studies/2026-12-07_t3-density-nvt/make_packages.sh
set -euo pipefail
rho=1.1817
src=studies/2026-11-28_box-size-1M-nvt1x/runs
out=studies/2026-12-07_t3-density-nvt/packages
py=ucmd-analysis/.venv/bin/python
export HDF5_USE_FILE_LOCKING=FALSE
mkdir -p "$out"
for k in 1 2 3; do
    run="$src/m1_1x_s$k/T20C"
    if ! grep -q '"state": "done"' "$run/status.json" 2>/dev/null; then
        echo "$run: not done" >&2
        exit 1
    fi
    pkg="$out/m1_1x_s${k}_rho.ucsys"
    if [ -d "$pkg" ]; then
        echo "$pkg exists, kept"
        continue
    fi
    "$py" tools/study/package_from_run.py "$run" "$pkg" --density-g-cm3 "$rho"
done
