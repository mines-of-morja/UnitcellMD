#!/usr/bin/env bash
# The EMC test of README §4, as a queue command job from the UnitcellMD root:
#     bash <this study>/run.sh             5 ns on the GPU, HIP double, about 3 h; exit 3 = time limit, submit the same again
#     STEPS=10000000 bash <this study>/run.sh    the one extension of README §4
#     SMOKE=1 bash <this study>/run.sh     on OpenMM's CPU platform; not a result
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
MOTION="$(cd "$HERE/../2026-12-30_r0-emc-thermostat-test" && pwd)"
ROOT="$(pwd)"
RUNS="${UCMD_RUNS_DIR:-$HOME/ucmd-runs}"
ARM="$RUNS/2026-12-12_pol-c0-neat-r0-lit/runs/emc_200/T25C"
ENGINE="$ROOT/ucmd-engine-pol-eb50e42"
OUT="$RUNS/2026-12-31_drude-com-thermostat/emc_200"
STEPS=${STEPS:-5000000}; PLATFORM=HIP; extra=()
[ -z "${SMOKE:-}" ] || { STEPS=${SMOKE_STEPS:-400}; PLATFORM=CPU; OUT="$OUT-smoke"; extra=(--smoke --save-every 200); }
[ "$(git -C "$ENGINE" rev-parse --short=7 HEAD)" = eb50e42 ] || { echo "$ENGINE is not at eb50e42 (run from the UnitcellMD root)" >&2; exit 2; }
[ -z "$(git -C "$ENGINE" status --porcelain -- bridge)" ] || { echo "the bridge in $ENGINE has local changes" >&2; exit 2; }
mkdir -p "$OUT"
IMAGE=ucmd-openmm:gfx906-hip
args=(--rm -i --init)
if [ "$PLATFORM" = HIP ]; then
  args+=(--device /dev/kfd --group-add "$(stat -c %g /dev/kfd)")
  for dev in ${UCMD_OPENMM_DEVICES:-/dev/dri/renderD129}; do args+=(--device "$dev" --group-add "$(stat -c %g "$dev")"); done
fi
for dir in "$HERE" "$MOTION" "$ROOT" "$RUNS"; do args+=(-v "$dir:$dir"); done
# a named container and a reaper, so that a killed client does not leave the container holding the GPU
NAME="ucmd-drude-com-$$-$(date +%s)"
setsid bash -c "while kill -0 $$ 2>/dev/null; do sleep 5; done; docker rm -f $NAME" < /dev/null > /dev/null 2>&1 &
{ git -C "$HERE" rev-parse HEAD; git -C "$ENGINE" rev-parse HEAD; docker image inspect -f '{{.Id}}' "$IMAGE"; } > "$OUT/versions.txt"
status=0
docker run "${args[@]}" --name "$NAME" -w "$OUT" --user "$(id -u):$(id -g)" -e HOME=/tmp -e PYTHONDONTWRITEBYTECODE=1 \
  -e PYTHONPATH="$ENGINE/bridge/src:$HERE:$MOTION" "$IMAGE" python "$HERE/liquid.py" --run-toml "$ARM/run.toml" \
  --reference "$ARM/out/backend-reference" --steps "$STEPS" --out "$OUT" --platform "$PLATFORM" "${extra[@]}" 2>&1 | tee -a "$OUT/run.log" || status=$?
[ "$status" = 0 ] || exit "$status"
PYTHONPATH="$MOTION" PYTHONDONTWRITEBYTECODE=1 "$ROOT/ucmd-analysis/.venv/bin/python" "$HERE/reading.py" "$OUT" ${SMOKE:+--skip-ps 0}
