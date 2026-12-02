#!/usr/bin/env bash
# Queue command job (after the NPT probe): package its end state, then submit the NVT study. From the UnitcellMD root.
set -euo pipefail
W="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
RUN="$W/studies/2026-12-03_gruber-novc-probe-25C/runs/probe_novc_s1/T25C"
OUT="$W/studies/2026-12-03_gruber-novc-nvt-25C/packages/probe_novc_s1.ucsys"
HDF5_USE_FILE_LOCKING=FALSE "$W/ucmd-analysis/.venv/bin/python" "$W/tools/study/package_from_run.py" "$RUN" "$OUT"
python3 "$W/tools/queue/ucmd_queue.py" submit study 2026-12-03_gruber-novc-nvt-25C --needs gpu-hip-mixed --priority 5 \
  --as gruber-electrolyte --title "Gruber no-VC NVT 10 ns 25C (probe)"
