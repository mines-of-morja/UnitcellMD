#!/usr/bin/env bash
# V-3 cross-check (README "Analysis"): configurational temperature of the molecule centres, 200 frames per arm,
# with docs/research/water-pressure/tconf.py (OpenMM CPU platform, bridge model of ucmd-engine-consist). Not judged.
# For the queue (--needs cpu), from the workspace root:  bash studies/2026-11-28_v3-thermo-consistency/run_tconf.sh ARM...
set -uo pipefail
cd "$(dirname "$0")/../.." || exit 1
S=studies/2026-11-28_v3-thermo-consistency
mkdir -p "$S/result/tconf"
export PYTHONPATH=ucmd-engine-consist/bridge/src HDF5_USE_FILE_LOCKING=FALSE
for a in "$@"; do
    pkg=$(sed -n 's/^system = "\.\.\/\.\.\/packages\/\(.*\)"$/\1/p' "$S/arms/$a/run.toml")
    [ -s "$S/result/tconf/$a.json" ] && continue
    nice -n 19 ucmd-engine/bridge/.venv/bin/python docs/research/water-pressure/tconf.py \
        "$S/packages/$pkg" "$S/arms/$a/out" 100 200 1.4 1e-5 "$S/result/tconf/$a.json"
done
