#!/usr/bin/env bash
# R1's Li+ pair fit (README.md): parameters, packages, fits, report. Host work, under 10 minutes, no queue, no QM.
#
#   bash studies/2026-12-31_r1-li-fit/run.sh
#
# UCMD_TOOLS: the folder with the venvs tools/oracle/.venv and ucmd-builder/.venv (default: this repository).
# Everything raw goes to local/ (git-ignored); result/r1_li_fit.json is the committed result.
set -euo pipefail
export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4

STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO="$(cd "$STUDY/../.." && pwd)"
TOOLS="${UCMD_TOOLS:-$REPO}"
PY="$TOOLS/tools/oracle/.venv/bin/python"
BUILD="$TOOLS/ucmd-builder/.venv/bin/ucmd-build"
LOCAL="$STUDY/local"
QM="$REPO/tools/qm/results"
FIT="$REPO/tools/abinitio/fit_li_pairs.py"
mkdir -p "$LOCAL/packages" "$STUDY/result"

# 1. R1's parameter file (charges sum exactly since #190). It is not committed: the source refuses one that is not reviewed.
"$PY" "$REPO/tools/qm/pol_r1_params.py" --out "$LOCAL/r1_params.json"

# 2. Topology, bonded terms and LJ of the base set: Li+, PF6- and one solvent, and the polarizable solvent packages of L7.
recipe() {  # name, forcefield block, component blocks
    printf 'format = "ucmd-build"\nversion = "0.1"\nname = "%s"\nseed = 1\n\n[forcefield]\n%s\n\n%s\n\n[box]\nlength_nm = 3.0\n\n[packing]\nmethod = "insertion"\ntolerance_nm = 0.2\n' \
        "$1" "$2" "$3" > "$LOCAL/packages/$1.toml"
    [ -d "$LOCAL/packages/$1.ucsys" ] || "$BUILD" build -q "$LOCAL/packages/$1.toml" -o "$LOCAL/packages/$1.ucsys"
}
comp() { printf '[[component]]\nname = "%s"\nmolecule = { library = "%s", set = "opls-aa-carbonates" }\ncount = 1\n\n' "$1" "$1"; }
base='source = "library"
set = "opls-aa-carbonates"'
pol='source = "qm-pol"
params = "../r1_params.json"'
for s in EC EMC DMC VC; do recipe "m0_$s" "$base" "$(comp Li; comp PF6; comp "$s")"; done
recipe pol_solvents "$pol" "$(comp EC; comp EMC; comp DMC; comp VC)"
recipe pol_salt "$pol" "$(comp Li; comp PF6)"

# 3. The fits. --target i at q = 1 is the design's objective; ii is run as the check that it is the same fit.
scan() { for s in "$@"; do printf '%s\n' "$QM/r1_li_scan_$s.json"; done; }
pk() { for s in "$@"; do printf '%s\n' "$LOCAL/packages/m0_$s.ucsys"; done; }
fit() {  # output, parameter file, target, solvents...
    local out=$1 params=$2 target=$3; shift 3
    "$PY" "$FIT" fit --model drude --r1-params "$params" --form 12-6 --target "$target" --q-li 1 \
        --package $(pk "$@") --curves $(scan "$@") --out "$LOCAL/$out.json"
}
pf6() {  # output, parameter file: Li-F, one fit of its own
    "$PY" "$FIT" fit --model drude --r1-params "$2" --form 12-6 --target i --q-li 1 --variant P \
        --package "$LOCAL/packages/m0_EC.ucsys" --curves "$QM/r1_li_scan_PF6FACE.json" --out "$LOCAL/$1.json"
}
fit fit_i "$LOCAL/r1_params.json" i EC EMC DMC VC
fit fit_ii "$LOCAL/r1_params.json" ii EC EMC DMC VC
pf6 fit_pf6 "$LOCAL/r1_params.json"

# 4. Sensitivity (information only): the printed q' of SI Table 7 and CL&P's for PF6-, everything else R1's.
"$PY" "$STUDY/r1_li.py" printed-params
fit fit_printed "$LOCAL/printed_params.json" i EC EMC DMC
pf6 fit_pf6_clp "$LOCAL/printed_params.json"

# 5. The rule, L7, the diagnosis. result/tail_qm.json comes from tail_qm.py (its docstring), run once (7 minutes of Psi4, 4 threads).
"$PY" "$STUDY/r1_li.py" report
