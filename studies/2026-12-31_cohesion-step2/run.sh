#!/usr/bin/env bash
# Cohesion step 2 (README.md): run one of the four studies with the study driver, as a queue command job.
#
#     bash <checkout>/studies/2026-12-31_cohesion-step2/run.sh liquid|ec|gas|ec-gas
#
# Tags: liquid and ec on gpu-hip-mixed (about 2 h and 1 h), gas and ec-gas on cpu (about 1.3 h and 0.4 h).
# The job starts in the UnitcellMD root (the worker's folder), whose driver, engine build and ucmd-build are used:
# the driver finds them next to itself (tools/study/ucmd_study.py). The worker sets the machine profile of the tag.
# On the GPU the engine is the one the queue's own study jobs use for gpu-hip-mixed, as SC-7 step 1a (EMC's control).
#
# Environment (all optional):
#   UCMD_WORKSPACE_ROOT  the UnitcellMD root (default: the current folder)
#   UCMD_STEP2_DATA      the folder with the four study folders that prepare.sh wrote (default: $HOME/ucmd-runs)
#   UCMD_STEP2_UCMD      the engine for the GPU studies (default: $HOME/.cache/ucmd-scan/ucmd)
#
# Exit codes: the driver's (0: every run complete). It is resumable: a stopped job continues from the checkpoints.
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO="$(cd "$HERE/../.." && pwd)"                    # the checkout with this study's plans
ROOT="${UCMD_WORKSPACE_ROOT:-$PWD}"
OUT="${UCMD_STEP2_DATA:-$HOME/ucmd-runs}"

refuse() { echo "cohesion step 2: $1; not started" >&2; exit 2; }
case "${1:-}" in
  liquid) s=2026-12-31_cohesion-step2; gpu=1 ;;
  ec) s=2026-12-31_cohesion-step2-ec; gpu=1 ;;
  gas) s=2026-12-31_cohesion-step2-gas; gpu=0 ;;
  ec-gas) s=2026-12-31_cohesion-step2-ec-gas; gpu=0 ;;
  *) refuse "usage: run.sh liquid|ec|gas|ec-gas" ;;
esac
d="$OUT/$s"
[ -f "$ROOT/tools/study/ucmd_study.py" ] || refuse "no study driver under $ROOT"
cmp -s "$REPO/studies/$s/study.toml" "$d/study.toml" || refuse "$d/study.toml differs from the checkout's plan"
compgen -G "$d/packages/*.ucsys" > /dev/null || refuse "no packages in $d (prepare.sh)"

args=(--retry-failed --stall-minutes 10 --nice 10)
if [ "$gpu" = 1 ]; then
  args+=(--ucmd "${UCMD_STEP2_UCMD:-$HOME/.cache/ucmd-scan/ucmd}")
fi
echo "cohesion step 2: $s, start $(date -Is)"
exec python3 "$ROOT/tools/study/ucmd_study.py" run "$d" "${args[@]}"
