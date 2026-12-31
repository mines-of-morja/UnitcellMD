#!/usr/bin/env bash
# The whole study: packages, then the four steps of neat_checks.py. Minutes on 4 threads; no GPU, no QM.
#
#   UCMD_TOOLS   the folder with ucmd-analysis/.venv, tools/oracle/.venv and ucmd-builder/.venv (default: this checkout)
#   UCMD_DATA    the folder whose studies/ holds the run data, for the DMC frames (default: this checkout)
#   UCMD_RUNS    the folder with the run folders of D3, set B and D2 (their pairs and frames; README "Inputs")
set -euo pipefail
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO="$(cd "$STUDY/../.." && pwd)"
TOOLS="${UCMD_TOOLS:-$REPO}"
DATA="${UCMD_DATA:-$REPO}"
: "${UCMD_RUNS:?set UCMD_RUNS to the folder with the run folders of D3, set B and D2}"
STEP0="$REPO/studies/2026-12-23_cohesion-step0"
CONF="$REPO/studies/2026-12-21_m1-conformers-qm"
LOCAL="$STUDY/local"
ANALYSIS="$TOOLS/ucmd-analysis/.venv/bin/python"
ORACLE="$TOOLS/tools/oracle/.venv/bin/python"
BUILD="$TOOLS/ucmd-builder/.venv/bin/ucmd-build"
export OPENMM_CPU_THREADS=4 OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 HDF5_USE_FILE_LOCKING=FALSE
mkdir -p "$LOCAL/packages" "$STEP0/local"

# 1. R1's parameter file, where the recipes of cohesion step 0 expect it
[ -f "$STEP0/local/r1_params_neat.json" ] ||
  "$ANALYSIS" "$REPO/tools/qm/pol_r1_params.py" --species EC DMC EMC --out "$STEP0/local/r1_params_neat.json"

# 2. One-molecule packages: R0 and R1 of the three solvents, M1 of EMC and DMC (the control)
for recipe in "$STEP0"/recipes/{emc,dmc}_{r0,r1}.toml "$STUDY"/recipes/ec_{r0,r1}.toml; do
  out="$LOCAL/packages/$(basename "$recipe" .toml).ucsys"
  [ -d "$out" ] || nice "$BUILD" build -q "$recipe" -o "$out"
done
for sp in EMC DMC; do
  out="$LOCAL/packages/${sp,,}_m1.ucsys"
  [ -d "$out" ] || nice "$BUILD" build -q "$CONF/$sp.toml" -o "$out"
done
[ "${1:-}" = packages ] && exit 0

# 3. The stored M1 frames of DMC (h5py), by cohesion step 0's own code; EMC's are D2's npz files. Step 0's result, from its
#    branch as long as PR #186 is open.
if [ ! -f "$STEP0/local/frames/dmc_pure_T25C.npz" ]; then
  "$ANALYSIS" - "$STEP0" "$DATA" <<'PY'
import sys
from pathlib import Path

step0, data = map(Path, sys.argv[1:])
sys.path.insert(0, str(step0))
import step0 as s

s.extract({"species": {"DMC": s.load_config()["species"]["DMC"]}}, data, step0 / "local" / "frames")
PY
fi
[ -f "$STEP0/result.json" ] ||
  git -C "$REPO" show origin/claude/cohesion-step0-result:studies/2026-12-23_cohesion-step0/result.json > "$LOCAL/step0_result.json"

# 4. The checks, and the table
run() { nice "$ORACLE" "$STUDY/neat_checks.py" "$@"; }
run conformers --out "$LOCAL/conformers.json"
run monomers --out "$LOCAL/monomers.json"
run pairs --runs "$UCMD_RUNS" --out "$LOCAL/pairs.json"
run liquid --runs "$UCMD_RUNS" --out "$LOCAL/liquid.json"
run report --local "$LOCAL" --out "$STUDY/result.json"
