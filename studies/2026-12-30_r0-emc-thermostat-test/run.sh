#!/usr/bin/env bash
# The Langevin run of this study (README §5), as a queue command job from the UnitcellMD root (the queue's checkout):
#     bash <this study>/run.sh            2.5 ns on the GPU, HIP double; exit 3 = time limit, submit the same again
#     STEPS=5500000 bash <this study>/run.sh    the one extension of README §4 (0.5 + 5 ns)
#     SMOKE=1 bash <this study>/run.sh    400 steps on OpenMM's CPU platform; no GPU, not a result
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT="$(pwd)"
RUNS="${UCMD_RUNS_DIR:-$HOME/ucmd-runs}"
ARM="$RUNS/2026-12-12_pol-c0-neat-r0-lit/runs/emc_200/T25C"
ENGINE="$ROOT/ucmd-engine-pol-eb50e42"
OUT="$RUNS/2026-12-30_r0-emc-thermostat-test/emc_200_langevin"
STEPS=${STEPS:-2500000}; PLATFORM=HIP
[ -z "${SMOKE:-}" ] || { STEPS=${SMOKE_STEPS:-400}; PLATFORM=CPU; OUT="$OUT-smoke"; }
for f in "$ARM/run.toml" "$ARM/out/backend-reference/reference.json" "$ENGINE/bridge/src/ucmd_bridge/drude.py"; do
  [ -f "$f" ] || { echo "missing $f (run from the UnitcellMD root)" >&2; exit 2; }
done
[ -z "$(git -C "$ENGINE" status --porcelain -- bridge)" ] || { echo "the bridge in $ENGINE has local changes" >&2; exit 2; }
mkdir -p "$OUT"
IMAGE=ucmd-openmm:gfx906-hip
args=(--rm -i --init)
if [ "$PLATFORM" = HIP ]; then
  args+=(--device /dev/kfd --group-add "$(stat -c %g /dev/kfd)")
  for dev in ${UCMD_OPENMM_DEVICES:-/dev/dri/renderD129}; do args+=(--device "$dev" --group-add "$(stat -c %g "$dev")"); done
fi
for dir in "$HERE" "$ROOT" "$RUNS"; do args+=(-v "$dir:$dir"); done
# a named container and a reaper, so that a killed client does not leave the container holding the GPU
NAME="ucmd-r0-langevin-$$-$(date +%s)"
setsid bash -c "while kill -0 $$ 2>/dev/null; do sleep 5; done; docker rm -f $NAME" < /dev/null > /dev/null 2>&1 &
{ git -C "$HERE" rev-parse HEAD; git -C "$ENGINE" rev-parse HEAD; docker image inspect -f '{{.Id}}' "$IMAGE"; } > "$OUT/versions.txt"
status=0
docker run "${args[@]}" --name "$NAME" -w "$OUT" --user "$(id -u):$(id -g)" -e HOME=/tmp -e PYTHONDONTWRITEBYTECODE=1 \
  -e PYTHONPATH="$ENGINE/bridge/src:$HERE" "$IMAGE" python "$HERE/liquid.py" --run-toml "$ARM/run.toml" \
  --reference "$ARM/out/backend-reference" --steps "$STEPS" --out "$OUT" --platform "$PLATFORM" ${SMOKE:+--smoke} 2>&1 | tee -a "$OUT/run.log" || status=$?
if [ "$status" = 0 ] && [ -z "${SMOKE:-}" ]; then
  docker run --rm -v "$HERE:$HERE" -v "$OUT:$OUT" --user "$(id -u):$(id -g)" -e HOME=/tmp -e PYTHONDONTWRITEBYTECODE=1 \
    "$IMAGE" python "$HERE/read_test.py" "$OUT" || status=1
fi
exit "$status"
