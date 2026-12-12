#!/usr/bin/env bash
# SC-7 step 2, the three-seed confirmation (design §4 item 4), after the solve (queue command job, cpu, --after the
# solve job). From the UnitcellMD root:
#     bash studies/2026-12-07_sc7-step1a/chain_confirm.sh
# The rule is README "Confirmation", fixed 2026-12-08 before the solve had a result (the author: "run the EMC refit
# again", 2026-12-08). Without a candidate nothing is submitted and the reason is in result/confirm.json (exit 0).
set -euo pipefail
W="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
A="$W/studies/2026-12-07_sc7-step1a"
cd "$W"
export HDF5_USE_FILE_LOCKING=FALSE
ucmd-builder/.venv/bin/python "$A/confirm.py" make
made=$(python3 -c "import json,sys; print(json.load(open(sys.argv[1]))['made'])" "$A/result/confirm.json")
if [ "$made" != "True" ]; then
  echo "no confirmation: see $A/result/confirm.json"
  exit 0
fi
liq=$(python3 tools/queue/ucmd_queue.py submit study 2026-12-08_sc7-confirm --needs gpu-hip-mixed --priority 3 \
  --as unitcellmd-74 --title "SC-7 confirmation liquids (3 seeds)")
gas=$(python3 tools/queue/ucmd_queue.py submit study 2026-12-08_sc7-confirm-gas --needs cpu --priority 3 \
  --as unitcellmd-74 --title "SC-7 confirmation gas (3 seeds)")
echo "$liq"; echo "$gas"
python3 tools/queue/ucmd_queue.py submit command --needs cpu --priority 3 --as unitcellmd-74 \
  --after "${liq%% *}" "${gas%% *}" --title "SC-7 confirmation analysis (README rule; starts no run)" \
  -- env HDF5_USE_FILE_LOCKING=FALSE ucmd-analysis/.venv/bin/python studies/2026-12-07_sc7-step1a/confirm.py analyze
echo "confirmation submitted, the analysis after it"
