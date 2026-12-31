#!/usr/bin/env bash
# Cohesion step 2 (README.md): R1's parameter file, the B2 templates and the packages of the four studies, written
# into the data folder. CPU, a few seconds. Run once before the queue jobs (README "Run"); the jobs check its output.
#
#     bash studies/2026-12-31_cohesion-step2/prepare.sh
#
# Environment (all optional):
#   UCMD_TOOLS       the folder with the venvs ucmd-analysis/.venv and ucmd-builder/.venv (default: this repository)
#   UCMD_DATA        the folder with the source packages, which are run data, not in git (default: this repository)
#   UCMD_STEP2_DATA  where the four study folders go (default: $HOME/ucmd-runs, on ext4 and mounted into the GPU
#                    container; a study folder is study.toml, packages/ and later runs/)
#
# A study folder that has runs/ already is left alone: new packages would not be the ones its runs used.
set -euo pipefail
trap 'echo "prepare.sh: failed at line $LINENO" >&2; exit 1' ERR

STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"  # this study folder (in the checkout)
REPO="$(cd "$STUDY/../.." && pwd)"                       # the repository root
TOOLS="${UCMD_TOOLS:-$REPO}"
SRC="${UCMD_DATA:-$REPO}"
OUT="${UCMD_STEP2_DATA:-$HOME/ucmd-runs}"
LOCAL="$STUDY/local"                                     # git-ignored: parameter file and B2 templates
STUDIES=(2026-12-31_cohesion-step2 2026-12-31_cohesion-step2-gas 2026-12-31_cohesion-step2-ec
         2026-12-31_cohesion-step2-ec-gas)

for s in "${STUDIES[@]}"; do
  if [ -d "$OUT/$s/runs" ]; then
    echo "prepare.sh: $OUT/$s has runs; nothing is rewritten" >&2
    exit 1
  fi
done

# Step 1: the scratch R1 parameter file (not the reviewed R1 file; as cohesion step 0). Always rewritten: it is
# deterministic, and after #190 its charges sum exactly, which make_packages.py checks to 1e-9 e.
mkdir -p "$LOCAL/packages"
"$TOOLS/ucmd-analysis/.venv/bin/python" "$REPO/tools/qm/pol_r1_params.py" --species EC DMC EMC \
  --out "$LOCAL/r1_params_neat.json"

# Step 2: the one-molecule B2 templates (recipes/), whose charges make_packages.py copies onto M1's liquids.
for sp in emc dmc; do
  rm -rf "$LOCAL/packages/${sp}_b2_one.ucsys"
  "$TOOLS/ucmd-builder/.venv/bin/ucmd-build" build -q "$STUDY/recipes/${sp}_b2.toml" \
    -o "$LOCAL/packages/${sp}_b2_one.ucsys"
done

# Step 3: the study plans and the packages (liquids and gas copies) into the data folder.
for s in "${STUDIES[@]}"; do
  mkdir -p "$OUT/$s"
  cp "$REPO/studies/$s/study.toml" "$OUT/$s/study.toml"
  rm -rf "$OUT/$s/packages"
done
"$TOOLS/ucmd-builder/.venv/bin/python" "$STUDY/make_packages.py" --data "$SRC" --studies "$OUT"
echo "prepare.sh: the four study folders are in $OUT"
