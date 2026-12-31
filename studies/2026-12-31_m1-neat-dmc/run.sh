#!/usr/bin/env bash
# One stage of one arm as a queue command job (tag gpu-hip-mixed), started in the UnitcellMD root:
#
#     bash <checkout>/studies/2026-12-31_m1-neat-dmc/run.sh PLAN ARM start|nvt|gka|gkb|d|all
#
# PLAN: 1 (this study, arm m1) or 2 (studies/2026-12-31_m1-dmc-sensitivity). Each stage is restartable: finished runs
# are skipped, a stopped one continues from its checkpoint. d = start and nvt (diffusion only); all = the four in order. The queue's own build of the tag is not used: it writes no
# velocities (#117), and without them the temperature of the molecule centres cannot be checked. As in the M1 control,
# the engine is ucmd-engine/ of the root, with its own machine profile. CONTROL_SMOKE=1: a few steps on the CPU.
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
case "${1:-}" in
  1) plan="$HERE/plan.toml" ;;
  2) plan="$HERE/../2026-12-31_m1-dmc-sensitivity/plan.toml" ;;
  *) echo "usage: run.sh 1|2 ARM start|nvt|gka|gkb|d|all" >&2; exit 2 ;;
esac
arm=${2:?ARM}
stage=${3:?STAGE}
[ -d ucmd-engine ] && [ -d tools/queue ] || { echo "not in the UnitcellMD root" >&2; exit 2; }
export HDF5_USE_FILE_LOCKING=FALSE
go() { echo "$arm $*: $(date -Is)"; python3 "$HERE/pipeline.py" "$plan" "$arm" "$@"; }
case "$stage" in
  start) go start ;;
  nvt) go nvt ;;
  gka) go gk a ;;
  gkb) go gk b ;;
  d) go start; go nvt ;;
  all) go start; go nvt; go gk a; go gk b ;;
  *) echo "unknown stage $stage" >&2; exit 2 ;;
esac
echo "$arm $stage: done $(date -Is)"
