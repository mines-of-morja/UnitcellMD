#!/usr/bin/env bash
# The variants of README §2, one after the other, as a queue command job from the UnitcellMD root:
#     bash <this study>/run.sh fixed     m1 q_r0 m1_lj no_torsion, 5 ns each, HIP mixed
#     bash <this study>/run.sh drude     drude_qm1, 5 ns, HIP double
#     bash <this study>/run.sh check     where the start check of README §3 differs, force by force (1 min)
# Finished variants are skipped; exit 3 = time limit, submit the same again. SMOKE=1: 1200 steps of each on the CPU, not a result.
set -euo pipefail
case "${1:-}" in
  fixed) names=(m1 q_r0 m1_lj no_torsion) ;;
  drude) names=(drude_qm1) ;;
  check) names=() ;;
  *) echo "usage: run.sh fixed|drude|check" >&2; exit 2 ;;
esac
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
STUDIES="$(dirname "$HERE")"
ROOT="$(pwd)"
RUNS="${UCMD_RUNS_DIR:-$HOME/ucmd-runs}"
LIT="$RUNS/2026-12-12_pol-c0-neat-r0-lit"
ENGINE="$ROOT/ucmd-engine-pol-eb50e42"
OUT="$RUNS/2026-12-31_emc-mobility-ladder"
STEPS=${STEPS:-5000000}; PLATFORM=HIP; extra=()
[ -z "${SMOKE:-}" ] || { STEPS=1200; PLATFORM=CPU; OUT="$OUT-smoke"; extra=(--save-every 400); }
[ "$(git -C "$ENGINE" rev-parse --short=7 HEAD)" = eb50e42 ] || { echo "$ENGINE is not at eb50e42 (run from the UnitcellMD root)" >&2; exit 2; }
mkdir -p "$OUT"
python3 "$HERE/variants.py" "$LIT/systems/emc_200/minimized.ucsys" "$ROOT/studies/2026-11-28_v1-viscosity-gk/packages/emc_s1_0p5.ucsys" \
  "$OUT/packages"
IMAGE=ucmd-openmm:gfx906-hip
args=(--rm -i --init)
if [ "$PLATFORM" = HIP ]; then
  args+=(--device /dev/kfd --group-add "$(stat -c %g /dev/kfd)")
  for dev in ${UCMD_OPENMM_DEVICES:-/dev/dri/renderD129}; do args+=(--device "$dev" --group-add "$(stat -c %g "$dev")"); done
fi
for dir in "$STUDIES" "$ROOT" "$RUNS"; do args+=(-v "$dir:$dir"); done
THERMOSTAT="$STUDIES/2026-12-31_drude-com-thermostat"; MOTION="$STUDIES/2026-12-30_r0-emc-thermostat-test"
if [ "$1" = check ]; then
  for name in m1:mixed drude_qm1:double; do for at in "" --displaced; do
    echo "##### $name ${at:-at the minimized start}"
    docker run "${args[@]}" --user "$(id -u):$(id -g)" -e HOME=/tmp -e PYTHONDONTWRITEBYTECODE=1 \
      -e PYTHONPATH="$ENGINE/bridge/src:$HERE:$THERMOSTAT:$MOTION" "$IMAGE" python "$HERE/startcheck.py" "$OUT/packages/${name%:*}.ucsys" \
      "$LIT/runs/emc_200/T25C/run.toml" Reference "$PLATFORM:${name#*:}" $at
  done; done | tee "$OUT/startcheck.txt"
  exit
fi
for name in "${names[@]}"; do
  [ ! -f "$OUT/$name/done" ] || continue
  mkdir -p "$OUT/$name"
  { git -C "$HERE" rev-parse HEAD; git -C "$ENGINE" rev-parse HEAD; docker image inspect -f '{{.Id}}' "$IMAGE"; } > "$OUT/$name/versions.txt"
  # a named container and a reaper, so that a killed client does not leave the container holding the GPU
  c="ucmd-ladder-$name-$$"
  setsid bash -c "while kill -0 $$ 2>/dev/null; do sleep 5; done; docker rm -f $c" < /dev/null > /dev/null 2>&1 &
  status=0
  docker run "${args[@]}" --name "$c" -w "$OUT/$name" --user "$(id -u):$(id -g)" -e HOME=/tmp -e PYTHONDONTWRITEBYTECODE=1 \
    -e PYTHONPATH="$ENGINE/bridge/src:$HERE:$THERMOSTAT:$MOTION" "$IMAGE" python "$HERE/ladder.py" --package "$OUT/packages/$name.ucsys" \
    --run-toml "$LIT/runs/emc_200/T25C/run.toml" --steps "$STEPS" --out "$OUT/$name" --platform "$PLATFORM" "${extra[@]}" 2>&1 \
    | tee -a "$OUT/$name/run.log" || status=$?
  [ "$status" = 0 ] || exit "$status"
  touch "$OUT/$name/done"
done
