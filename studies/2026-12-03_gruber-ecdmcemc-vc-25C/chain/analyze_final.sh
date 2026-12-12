#!/usr/bin/env bash
# Second-pass analysis of one Gruber NVT replica (queue command job, cpu). From the UnitcellMD root:
#   bash studies/2026-12-03_gruber-ecdmcemc-vc-25C/chain/analyze_final.sh STUDY K
# STUDY = studies/ folder of the NVT study (…-vc-nvt-25C or its -b batch), K = replica number (1..3).
# Writes next to the first-pass files: transport_<tag>_yh.* (formal charges, with the Yeh–Hummer correction of D;
# η = 2.83145 mPa s is the measured viscosity of this electrolyte at 25 °C, 1 M row of the Gruber 2026 SI CSV; it is a
# measured input, not a result of this simulation) and stefan_maxwell_<tag>.json (pseudo-ternary Li / PF6 / solvent, and
# all six species). T0 = 298.15 K, never the thermostat target (ADR 0020). Skips the first 500 ps.
set -euo pipefail
W="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"
study=${1:?study folder name}
k=${2:?replica number}
tag="${study#2026-12-0?_gruber-vc-nvt-25C}"; tag="s$k${tag:+_${tag#-}}"
traj=$(ls "$W/studies/$study/runs/gruber_vc_s$k"/T*/out/trajectory.h5)
out="$W/studies/$study/result"
mkdir -p "$out"
export HDF5_USE_FILE_LOCKING=FALSE
A="$W/ucmd-analysis/.venv/bin/ucmd-analyze"
"$A" transport "$traj" --skip-ps 500 --temperature-K 298.15 --blocks 5 --charges formal --viscosity-mPa-s 2.83145 \
  > "$out/transport_${tag}_yh.txt" 2> "$out/transport_${tag}_yh.err"
"$A" stefan-maxwell "$traj" --skip-ps 500 --temperature-K 298.15 --blocks 5 --merge solvent=EC,DMC,EMC,VC \
  > "$out/stefan_maxwell_${tag}.json" 2> "$out/stefan_maxwell_${tag}.err"
"$A" stefan-maxwell "$traj" --skip-ps 500 --temperature-K 298.15 --blocks 5 \
  > "$out/stefan_maxwell6_${tag}.json" 2> "$out/stefan_maxwell6_${tag}.err"
echo "$tag done"
