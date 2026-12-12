#!/usr/bin/env bash
# SC-7 solve (design §4 item 3) after step 1b's liquid and gas jobs (queue command job, cpu, --after both; submitted by
# chain_1b.sh). From the UnitcellMD root:
#     bash studies/2026-12-07_sc7-step1a/chain_solve.sh
# The rule is README "Solve", fixed before the step-1a liquids were read. It writes result/solve.json and starts
# nothing: the three-seed confirmation of the candidate (design §4 item 4) is the author's step.
set -euo pipefail
W="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
A="$W/studies/2026-12-07_sc7-step1a"
cd "$W"
export HDF5_USE_FILE_LOCKING=FALSE
ucmd-analysis/.venv/bin/python "$A/solve.py" "$A/result/step1a.json" "$A/result/place_1b.json" "$A/result/solve.json"
