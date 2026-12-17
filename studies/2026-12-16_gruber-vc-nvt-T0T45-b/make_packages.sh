#!/usr/bin/env bash
# Queue command job (a few seconds, on the GPU worker so that the order holds), after the NPT study ../2026-12-16_gruber-vc-npt-T0T45-b: its four ends, scaled to the mean
# volume of their last 500 ps, become the packages of this study. From the UnitcellMD root. Existing packages are kept.
set -euo pipefail
export HDF5_USE_FILE_LOCKING=FALSE
NPT=studies/2026-12-16_gruber-vc-npt-T0T45-b
NVT=studies/2026-12-16_gruber-vc-nvt-T0T45-b
for T in 0 45; do for s in s2 s3; do
  run="$NPT/runs/gruber_vc_$s/T${T}C"; out="$NVT/packages/gruber_vc_T${T}_$s.ucsys"
  python3 -c "import json,sys; s=json.load(open(sys.argv[1]))['state']; sys.exit(0 if s == 'done' else f'{sys.argv[1]}: {s}')" "$run/status.json"
  # built under another name first, so that a stopped job leaves no half package
  if [ ! -e "$out" ]; then
    tmp="$NVT/packages/tmp-$$-T${T}_$s"
    ucmd-analysis/.venv/bin/python tools/study/package_from_run.py "$run" "$tmp"
    mv "$tmp" "$out"
  fi
done; done
ls "$NVT/packages"
