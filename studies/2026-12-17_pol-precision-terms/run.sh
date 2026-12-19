#!/usr/bin/env bash
# Issue #73, option (c): the precision diagnosis of README.md, as a queue command job from the UnitcellMD root. Never by hand.
#     bash studies/2026-12-17_pol-precision-terms/run.sh cpu     # Reference and CPU platforms (--needs cpu, ~10-20 min)
#     bash studies/2026-12-17_pol-precision-terms/run.sh gpu     # Reference, HIP mixed, HIP double, timing (--needs gpu-hip-double-pol)
# Input: the conformance configuration of job 6d27 (studies/2026-12-12_pol-chain-smoke, run r0_m1start, local data).
# Bridge: the worktree ucmd-engine-pol-eb50e42 (ucmd-engine main with POL-D3p), the code the -pol queue tags switch to. Output: out/<mode>/ here (small JSON).
set -euo pipefail
MODE=${1:?usage: run.sh cpu|gpu}
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
W="$(cd "$HERE/../.." && pwd)"
ENGINE="${PRECISION_ENGINE:-$W/ucmd-engine-pol-eb50e42}"
RUN="$W/studies/2026-12-12_pol-chain-smoke/runs/r0_m1start/T20C"
for f in "$RUN/run.toml" "$RUN/out/backend-reference/reference.json" "$ENGINE/bridge/src/ucmd_bridge/drude.py"; do
  [ -e "$f" ] || { echo "missing input: $f" >&2; exit 2; }
done
if [ -n "$(git -C "$ENGINE" status --porcelain -- bridge)" ]; then
  echo "the bridge in $ENGINE has uncommitted changes; refusing to run" >&2
  exit 2
fi
# The container of run_gpu.sh sees only the workspace, and the run folder may be a link to another disk
# (tools/study/runs_on_ext4.sh): stage the inputs here, same relative layout as in the study.
IN="$HERE/out/in-$MODE"
SYSTEM=$(sed -n 's/^system = "\(.*\)"$/\1/p' "$RUN/run.toml")
rm -rf "$IN"
mkdir -p "$IN/runs/r0_m1start/T20C"
cp -L "$RUN/run.toml" "$IN/runs/r0_m1start/T20C/"
cp -rL "$RUN/out/backend-reference" "$IN/runs/r0_m1start/T20C/reference"
mkdir -p "$(dirname "$IN/runs/r0_m1start/T20C/$SYSTEM")"
cp -rL "$RUN/$SYSTEM" "$IN/runs/r0_m1start/T20C/$SYSTEM"
RUN="$IN/runs/r0_m1start/T20C"
echo "bridge: $(git -C "$ENGINE" rev-parse --short HEAD); $(date -Is)"
case "$MODE" in
  cpu)
    PYTHONPATH="$ENGINE/bridge/src" PYTHONDONTWRITEBYTECODE=1 nice -n 10 "$W/tools/oracle/.venv/bin/python" \
      "$HERE/precision_terms.py" "$RUN/run.toml" "$RUN/reference" "$HERE/out/cpu" --platforms Reference,CPU ;;
  gpu)
    bash "$ENGINE/validation/pol-d3-drude/run_gpu.sh" "$HERE/precision_terms.py" "$RUN/run.toml" \
      "$RUN/reference" "$HERE/out/gpu" --platforms Reference,HIP:mixed,HIP:double --timing-steps 5000 ;;
  *) echo "unknown mode $MODE" >&2; exit 2 ;;
esac
echo "done $(date -Is)"
