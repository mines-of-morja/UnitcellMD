#!/usr/bin/env bash
# One plain-OpenMM reference run of this study (README §2) as a queue command job, from the UnitcellMD root
# (the checkout that holds V-1's packages and runs):
#     bash <this study>/run.sh s1          # s1, s2, s3: the V-1 packages emc_s{1,2,3}_0p5 and runs emc_s{1,2,3}a
# Output: ${UCMD_RUNS_DIR:-~/ucmd-runs}/2026-12-21_emc-openmm-crosscheck/runs/RUN (ext4, studies/README.md).
# REF_SMOKE=1: 2000 steps on OpenMM's CPU platform in runs/smoke-RUN (plumbing only; no GPU).
set -euo pipefail
RUN=${1:?usage: run.sh s1|s2|s3}
case "$RUN" in s[123]) ;; *) echo "unknown run $RUN" >&2; exit 2 ;; esac
N=${RUN#s}
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT="$(pwd)"
V1="$ROOT/studies/2026-11-28_v1-viscosity-gk"
PKG="$V1/packages/emc_s${N}_0p5.ucsys"
V1RUN="$V1/runs/emc_s${N}a"
for f in "$PKG/system.json" "$V1RUN/out/backend-reference/reference.json" "$V1RUN/temperatures.json" \
         "$ROOT/tools/oracle/oracle.py"; do
  [ -f "$f" ] || { echo "missing $f (run from the UnitcellMD root)" >&2; exit 2; }
done
# V-1's target T0 - (2/3) dT_half is for a thermostat that holds the on-step kinetic energy (ADR 0020). OpenMM's
# NoseHooverIntegrator holds the half-step one, so the same T0 of the slow modes needs T0 + (1/3) dT_half = 300.16 K.
TSET=$(python3 -c 'import json,sys; t = json.load(open(sys.argv[1])); print(repr(t["T0_K"] + (t["T0_K"] - t["T_set_K"]) / 2))' "$V1RUN/temperatures.json")
STEPS=600000; PLATFORM=HIP; PRECISION=mixed
OUTBASE="${UCMD_RUNS_DIR:-$HOME/ucmd-runs}/2026-12-21_emc-openmm-crosscheck/runs"
OUT="$OUTBASE/$RUN"
if [ -n "${REF_SMOKE:-}" ]; then STEPS=2000; PLATFORM=CPU; PRECISION=double; OUT="$OUTBASE/smoke-$RUN"; fi
mkdir -p "$OUT"
IMAGE=ucmd-openmm:gfx906-hip
args=(--rm -i --init)
if [ "$PLATFORM" = HIP ]; then
  args+=(--device /dev/kfd --group-add "$(stat -c %g /dev/kfd)")
  for dev in ${UCMD_OPENMM_DEVICES:-/dev/dri/renderD129}; do
    args+=(--device "$dev" --group-add "$(stat -c %g "$dev")")
  done
fi
for dir in "$HERE" "$ROOT" "$OUT"; do args+=(-v "$dir:$dir"); done
# a named container and a reaper, as in ucmd-engine/bridge/docker/ucmd-openmm-docker.sh: a killed client must not
# leave the container holding the GPU
NAME="ucmd-openmm-crosscheck-$$-$(date +%s)"
args+=(--name "$NAME")
setsid bash -c "while kill -0 $$ 2>/dev/null; do sleep 5; done; docker rm -f $NAME" < /dev/null > /dev/null 2>&1 &
args+=(-e "UCMD_OPENMM_IMAGE=$IMAGE" -e "UCMD_OPENMM_IMAGE_ID=$(docker image inspect -f '{{.Id}}' "$IMAGE")")
git -C "$HERE" rev-parse HEAD > "$OUT/study_commit.txt"
echo "$RUN: $(date -Is) start, T_set $TSET K, $STEPS steps, $PLATFORM $PRECISION"
status=0
docker run "${args[@]}" -w "$OUT" --user "$(id -u):$(id -g)" -e HOME=/tmp "$IMAGE" \
  python "$HERE/ref_run.py" --package "$PKG" --reference "$V1RUN/out/backend-reference" --oracle "$ROOT/tools/oracle" \
  --t-set "$TSET" --seed $((20261221 + N)) --steps "$STEPS" --out "$OUT" --platform "$PLATFORM" \
  --precision "$PRECISION" 2>&1 | tee -a "$OUT/run.log" || status=$?
echo "$RUN: $(date -Is) exit $status"
exit "$status"
