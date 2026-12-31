#!/usr/bin/env bash
# Cohesion step 0 (README.md): the whole step on the CPU, in five steps; each skips what is already done.
#
# Queue (the author submits, after their yes to proposal B question 1; README "Run"):
#   python3 tools/queue/ucmd_queue.py submit command --needs cpu --as <session> \
#       --title "cohesion step 0 (about 1.5 h CPU)" -- bash studies/2026-12-23_cohesion-step0/run.sh
#
# Environment (all optional):
#   UCMD_TOOLS  the folder with the venvs ucmd-analysis/.venv, tools/oracle/.venv and ucmd-builder/.venv
#               (default: this repository)
#   UCMD_DATA   the folder with the run data the frames come from (default: this repository)
#   SMOKE=1     the smoke test: frame 0 of EMC (M1), DMC (M1 and R1) and EC (M0), into local/smoke. Numbers only:
#               the report withholds every verdict.
#
# Exit codes (studies/README.md rule 6; tools/queue/docs/agents.md): 0 complete, 1 failed. No step stops at a time
# limit, so there is no 3: a stopped job starts again from the beginning and skips what is done.
set -euo pipefail
trap 'echo "run.sh: failed at line $LINENO" >&2; exit 1' ERR

STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"  # this study folder
REPO="$(cd "$STUDY/../.." && pwd)"                       # the repository root (tools/, docs/, studies/)
TOOLS="${UCMD_TOOLS:-$REPO}"
DATA="${UCMD_DATA:-$REPO}"
ANALYSIS="$TOOLS/ucmd-analysis/.venv/bin/python"         # h5py (frames), ucmd_analysis (the gas constant)
ORACLE="$TOOLS/tools/oracle/.venv/bin/python"            # OpenMM (energies)
BUILD="$TOOLS/ucmd-builder/.venv/bin/ucmd-build"         # the variant packages
LOCAL="$STUDY/local"                                     # git-ignored: parameters, packages, frames, energies
mkdir -p "$LOCAL/packages"

# Step 1: the scratch R1 parameter file. It is not the reviewed R1 file (README, "R1 as written"). Neat solvents need
# no Li+ overrides and no r_CoM: missing_k_lj lists only pairs with ions, which no package here contains.
if [ ! -f "$LOCAL/r1_params_neat.json" ]; then
  "$ANALYSIS" "$REPO/tools/qm/pol_r1_params.py" --species EC DMC EMC --out "$LOCAL/r1_params_neat.json"
fi

# Step 2: the variant packages B1, B2, R0 and R1 of EMC and DMC (recipes/). One molecule each: only the molecule type
# and the force field are used; fixed_structure.py puts them on the stored frames (--composition).
for recipe in "$STUDY"/recipes/*.toml; do
  name="$(basename "$recipe" .toml)"
  if [ ! -d "$LOCAL/packages/$name.ucsys" ]; then
    "$BUILD" build -q "$recipe" -o "$LOCAL/packages/$name.ucsys"
  fi
done

# Step 3: the stored frames (EMC: D2's 33; DMC: 26; EC: 31) into local/frames.
"$ANALYSIS" "$STUDY/step0.py" extract --data "$DATA"

if [ "${SMOKE:-0}" = 1 ]; then
  # Steps 4 and 5 of the smoke test: frame 0 only, local/smoke and local/result_smoke.json.
  "$ORACLE" "$STUDY/step0.py" compute --data "$DATA" --frames 0 --runs emc_s1a --models m1
  "$ORACLE" "$STUDY/step0.py" compute --data "$DATA" --frames 0 --species DMC --models m1 r1
  "$ORACLE" "$STUDY/step0.py" compute --data "$DATA" --frames 0 --species EC
  "$ANALYSIS" "$STUDY/step0.py" report --terms "$LOCAL/smoke"
  exit 0
fi

# Step 4: the energies, one JSON per run and model, into local/terms.
"$ORACLE" "$STUDY/step0.py" compute --data "$DATA"

# Step 5: rules 0a and 0b, local/result.json.
"$ANALYSIS" "$STUDY/step0.py" report --terms "$LOCAL/terms"
