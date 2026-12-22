#!/usr/bin/env bash
# Issue #73, proposal P1 (README §8): which particles carry the force deviation. A queue command job from the UnitcellMD
# root, after the author's go. Never by hand.
#     bash studies/2026-12-17_pol-precision-terms/breakdown.sh cpu    # Reference against CPU (--needs cpu, about 5 min)
#     bash studies/2026-12-17_pol-precision-terms/breakdown.sh gpu    # Reference against HIP mixed (--needs gpu-hip-double-pol)
# Same inputs, bridge and staging as run.sh. Output: out/breakdown-<mode>/force_breakdown.json here (small JSON).
set -euo pipefail
MODE=${1:?usage: breakdown.sh cpu|gpu}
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
# The container of run_gpu.sh sees only the workspace: stage the inputs here (as run.sh does).
IN="$HERE/out/in-breakdown-$MODE"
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
      "$HERE/force_breakdown.py" "$RUN/run.toml" "$HERE/out/breakdown-cpu" --reference-dir "$RUN/reference" \
      --platforms Reference,CPU ;;
  gpu)
    bash "$ENGINE/validation/pol-d3-drude/run_gpu.sh" "$HERE/force_breakdown.py" "$RUN/run.toml" \
      "$HERE/out/breakdown-gpu" --reference-dir "$RUN/reference" --platforms Reference,HIP:mixed ;;
  *) echo "unknown mode $MODE" >&2; exit 2 ;;
esac
echo "done $(date -Is)"
