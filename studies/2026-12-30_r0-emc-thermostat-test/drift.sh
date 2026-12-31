#!/usr/bin/env bash
# README §7: the energy-drift cases, as a queue command job from the UnitcellMD root (about 30 min on the GPU).
#     SMOKE=1 bash <this study>/drift.sh    0.8 ps per case on the CPU; not a result
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT="$(pwd)"
RUNS="${UCMD_RUNS_DIR:-$HOME/ucmd-runs}"
ARM="$RUNS/2026-12-12_pol-c0-neat-r0-lit/runs/emc_200/T25C"
ENGINE="$ROOT/ucmd-engine-pol-eb50e42"
OUT="$RUNS/2026-12-30_r0-emc-thermostat-test/drift"
extra=()
[ -z "${SMOKE:-}" ] || { OUT="$OUT-smoke"; extra=(--platform CPU --ps 0.8 --skip-ps 0); }
[ -f "$ENGINE/bridge/src/ucmd_bridge/drude.py" ] || { echo "run from the UnitcellMD root" >&2; exit 2; }
mkdir -p "$OUT"
args=(--rm -i --init)
if [ -z "${SMOKE:-}" ]; then
  args+=(--device /dev/kfd --group-add "$(stat -c %g /dev/kfd)")
  for dev in ${UCMD_OPENMM_DEVICES:-/dev/dri/renderD129}; do args+=(--device "$dev" --group-add "$(stat -c %g "$dev")"); done
fi
for dir in "$HERE" "$ROOT" "$RUNS"; do args+=(-v "$dir:$dir"); done
# a named container and a reaper, so that a killed client does not leave the container holding the GPU
NAME="ucmd-r0-drift-$$-$(date +%s)"
setsid bash -c "while kill -0 $$ 2>/dev/null; do sleep 5; done; docker rm -f $NAME" < /dev/null > /dev/null 2>&1 &
docker run "${args[@]}" --name "$NAME" -w "$OUT" --user "$(id -u):$(id -g)" -e HOME=/tmp -e PYTHONDONTWRITEBYTECODE=1 \
  -e PYTHONPATH="$ENGINE/bridge/src" ucmd-openmm:gfx906-hip python "$HERE/drift.py" --run-toml "$ARM/run.toml" \
  --out "$OUT" "${extra[@]}" 2>&1 | tee -a "$OUT/run.log"
