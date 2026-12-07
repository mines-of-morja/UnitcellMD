#!/usr/bin/env bash
# Preliminary transport analysis of one finished Gruber NVT replica (queue command job, cpu). From the UnitcellMD root:
#   bash studies/2026-12-03_gruber-ecdmcemc-vc-25C/chain/analyze_prelim.sh 1 [STUDY]
# STUDY defaults to 2026-12-03_gruber-vc-nvt-25C (batch a); for 2026-12-04_gruber-vc-nvt-25C-b the files get the tag sK_b.
# Not the final analysis (that needs all 3 replicas, the T_com check and the Stefan-Maxwell step). Analysis temperature T0 = 298.15 K,
# never the thermostat target (ADR 0020). Skips the first 500 ps. Both charge conventions (formal: Lehnert's Eq. 4; scaled: zeta 0.75).
set -euo pipefail
W="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"
k=${1:?replica number}
study=${2:-2026-12-03_gruber-vc-nvt-25C}
tag="${study#2026-12-0?_gruber-vc-nvt-25C}"; tag="s$k${tag:+_${tag#-}}"
traj="$W/studies/$study/runs/gruber_vc_s$k/T21.4832C/out/trajectory.h5"
out="$W/studies/$study/result"
mkdir -p "$out"
export HDF5_USE_FILE_LOCKING=FALSE
for ch in formal scaled; do
  "$W/ucmd-analysis/.venv/bin/ucmd-analyze" transport "$traj" --skip-ps 500 --temperature-K 298.15 --blocks 5 --charges $ch \
    > "$out/transport_${tag}_$ch.txt" 2> "$out/transport_${tag}_$ch.err" || { cat "$out/transport_${tag}_$ch.err"; exit 1; }
done
head -40 "$out/transport_${tag}_formal.txt"
