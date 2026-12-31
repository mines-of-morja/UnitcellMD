#!/bin/bash
# Run SCRIPT for every line of runs.tsv, two processes, one thread each; finished outputs are kept.
# usage: R=... S=... PY=... run_all.sh OUTDIR [label pattern]
set -u
here=$(dirname "$(readlink -f "$0")"); out=$1; pat=${2:-.}; mkdir -p "$out"
export HDF5_USE_FILE_LOCKING=FALSE OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
grep -v '^#' "$here/runs.tsv" | grep -E "$pat" | while IFS=$'\t' read -r label path t0 skip nmax _; do
  f=${path/#R/$R}; f=${f/#S/$S}/out/trajectory.h5; [ -f "$f" ] || f=${f/\/out\//\/}
  o="$out/${label//\//_}.json"; [ -s "$o" ] || printf '%s\0' "$f" "$t0" "$skip" "$nmax" "$o"
done | xargs -0 -r -n 5 -P 2 nice "$PY" "$here/speeds.py"
