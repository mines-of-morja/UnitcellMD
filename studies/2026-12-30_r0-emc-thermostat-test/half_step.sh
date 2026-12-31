#!/usr/bin/env bash
# README §9: arm L's EMC run with half the time step, by the same bridge, as a queue command job from the UnitcellMD root.
#     bash <this study>/half_step.sh            5 ns on the GPU, HIP double, about 5 h; continues from its checkpoint
#     SMOKE=1 bash <this study>/half_step.sh    40 steps on OpenMM's Reference platform; not a result
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT="$(pwd)"
RUNS="${UCMD_RUNS_DIR:-$HOME/ucmd-runs}"
ARM="$RUNS/2026-12-12_pol-c0-neat-r0-lit/runs/emc_200/T25C"
ENGINE="$ROOT/ucmd-engine-pol-eb50e42"
OUT="$RUNS/2026-12-30_r0-emc-thermostat-test/emc_200_half_step"
extra=(--platform HIP --precision double)
[ -z "${SMOKE:-}" ] || { OUT="$OUT-smoke"; extra=(--platform Reference); }
[ "$(git -C "$ENGINE" rev-parse --short=7 HEAD)" = eb50e42 ] || { echo "$ENGINE is not at eb50e42 (run from the UnitcellMD root)" >&2; exit 2; }
[ -z "$(git -C "$ENGINE" status --porcelain -- bridge)" ] || { echo "the bridge in $ENGINE has local changes" >&2; exit 2; }
export UCMD_OPENMM_MOUNTS="$RUNS"  # arm L's system and reference
mkdir -p "$OUT"
cd "$OUT"
# arm L's run.toml; the output and momentum intervals keep their length in time, except a trajectory frame every 1 ps
python3 "$HERE/half_step_toml.py" "$ARM/run.toml" run.toml ${SMOKE:+--smoke}
{ git -C "$HERE" rev-parse HEAD; git -C "$ENGINE" rev-parse HEAD; } > versions.txt
[ ! -f out/checkpoint.ucchk ] || extra+=(--restart out/checkpoint.ucchk)
"$ENGINE/bridge/docker/ucmd-openmm-docker-hip.sh" run run.toml --reference "$ARM/out/backend-reference" "${extra[@]}" 2>&1 | tee -a run.log
"$ROOT/ucmd-analysis/.venv/bin/python" "$HERE/half_step_reading.py" "$OUT" ${SMOKE:+--skip-ps 0}
