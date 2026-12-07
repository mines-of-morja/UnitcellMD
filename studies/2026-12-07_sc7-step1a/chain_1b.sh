#!/usr/bin/env bash
# SC-7: step 1a analysis -> step 1b placement -> step 1b packages and queue jobs (queue command job, cpu, --after the
# step-1a liquid job). From the UnitcellMD root:
#     bash studies/2026-12-07_sc7-step1a/chain_1b.sh
# The placement rule is README "Step 1b placement", fixed before the liquids ran. If it says stop, nothing is submitted
# and the reason is in result/place_1b.json (exit 0: a stop is a result, not a failure).
set -euo pipefail
W="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
A="$W/studies/2026-12-07_sc7-step1a"
B="$W/studies/2026-12-07_sc7-step1b"
BG="$W/studies/2026-12-07_sc7-step1b-gas"
cd "$W"
export HDF5_USE_FILE_LOCKING=FALSE
ucmd-analysis/.venv/bin/python "$A/analyze.py" "$A/result/step1a.json" > /dev/null
python3 "$A/place_1b.py" "$A/result/step1a.json" "$A/result/place_1b.json"
read -r go s_eps s_sigma < <(python3 -c "import json,sys; d=json.load(open(sys.argv[1])); print(d['go'], d.get('s_eps',''), d.get('s_sigma',''))" "$A/result/place_1b.json")
if [ "$go" != "True" ]; then
  echo "step 1b NOT placed: see $A/result/place_1b.json"
  exit 0
fi
ucmd-builder/.venv/bin/python "$A/make_packages.py" --tag 1b --s-eps "$s_eps" --s-sigma "$s_sigma" \
  --liquid-dir "$B" --gas-dir "$BG" \
  --note "SC-7 step 1b sigma point (design §6 item 1, placed by README rule): a probe value, not a model parameter"
liq=$(python3 tools/queue/ucmd_queue.py submit study 2026-12-07_sc7-step1b --needs gpu-hip-mixed --priority 3 \
  --as claude-gruber --title "SC-7 step 1b liquid (s_eps $s_eps, s_sigma $s_sigma)")
gas=$(python3 tools/queue/ucmd_queue.py submit study 2026-12-07_sc7-step1b-gas --needs cpu --priority 3 \
  --as claude-gruber --title "SC-7 step 1b gas (s_eps $s_eps, s_sigma $s_sigma)")
echo "$liq"; echo "$gas"
python3 tools/queue/ucmd_queue.py submit command --needs cpu --priority 3 --as claude-gruber \
  --after "${liq%% *}" "${gas%% *}" --title "SC-7 solve (README rule; starts no run)" \
  -- bash studies/2026-12-07_sc7-step1a/chain_solve.sh
echo "step 1b placed at s_eps $s_eps, s_sigma $s_sigma and submitted, the solve after it"
