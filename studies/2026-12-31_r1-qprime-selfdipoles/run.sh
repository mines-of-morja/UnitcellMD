#!/usr/bin/env bash
# The whole study: R1's parameters and packages, the fit, the candidate's packages, the checks. Minutes on 4 threads; no GPU, no QM.
# The candidate stays in local/ (outside git); it goes into no template.
#
#   UCMD_TOOLS   the folder with ucmd-analysis/.venv, tools/oracle/.venv and ucmd-builder/.venv (default: this checkout)
#   UCMD_RUNS    the folder with the run folders of D3 and set B (their pairs, as in the study before)
set -euo pipefail
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO="$(cd "$STUDY/../.." && pwd)"
TOOLS="${UCMD_TOOLS:-$REPO}"
[ "${1:-}" = packages ] || : "${UCMD_RUNS:?set UCMD_RUNS to the folder with the run folders of D3 and set B}"
LOCAL="$STUDY/local"
ANALYSIS="$TOOLS/ucmd-analysis/.venv/bin/python"
ORACLE="$TOOLS/tools/oracle/.venv/bin/python"
BUILD="$TOOLS/ucmd-builder/.venv/bin/ucmd-build"
export OPENMM_CPU_THREADS=4 OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 HDF5_USE_FILE_LOCKING=FALSE
mkdir -p "$LOCAL/packages" "$LOCAL/recipes"

# One molecule of $1 with the parameter file of model $2 (r1 or r1c). PF6- gets a Li+ beside it, because a package must be neutral;
# only the PF6 molecule type is used.
package() {
  local sp="$1" model="$2" name counter=""
  name="$(echo "$sp" | tr '[:upper:]' '[:lower:]')_$model"
  [ -d "$LOCAL/packages/$name.ucsys" ] && return
  if [ "$sp" = PF6 ]; then
    counter=$'[[component]]\nname = "Li"\nmolecule = { library = "Li", set = "opls-aa-carbonates" }\ncount = 1\n'
  fi
  cat > "$LOCAL/recipes/$name.toml" <<TOML
format = "ucmd-build"
version = "0.1"
name = "$name"
description = "$sp, one molecule, parameters ${model}_params.json"
seed = 20261231

[[component]]
name = "$sp"
molecule = { library = "$sp", set = "opls-aa-carbonates" }
count = 1

$counter
[forcefield]
source = "qm-pol"
params = "../${model}_params.json"

[box]
length_nm = 3.0

[packing]
method = "insertion"
tolerance_nm = 0.2
TOML
  nice "$BUILD" build -q "$LOCAL/recipes/$name.toml" -o "$LOCAL/packages/$name.ucsys"
}
run() { nice "$ORACLE" "$STUDY/refit.py" "$@"; }

# 1. R1's parameter file (its q' are the fit without self-dipoles) and packages
[ -f "$LOCAL/r1_params.json" ] ||
  "$ANALYSIS" "$REPO/tools/qm/pol_r1_params.py" --species EC DMC EMC VC Li PF6 --out "$LOCAL/r1_params.json"
for sp in EC DMC EMC VC PF6; do package "$sp" r1; done

# 2. The fit, and the candidate's packages (from scratch: the charges may have changed)
run fit --params "$LOCAL/r1_params.json" --candidate "$LOCAL/r1c_params.json" --out "$LOCAL/fit.json"
for sp in EC DMC EMC VC; do
  rm -rf "${LOCAL:?}/packages/$(echo "$sp" | tr '[:upper:]' '[:lower:]')_r1c.ucsys"
  package "$sp" r1c
done
[ "${1:-}" = packages ] && exit 0

# 3. The checks, and the table
run limits --out "$LOCAL/limits.json"
run monomers --out "$LOCAL/monomers.json"
run conformers --out "$LOCAL/conformers.json"
run pairs --runs "$UCMD_RUNS" --out "$LOCAL/pairs.json"
run report --local "$LOCAL" --out "$STUDY/result.json"
