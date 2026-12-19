#!/usr/bin/env bash
# The two start packages of the pol-chain smoke study (README.md, "Packages"):
#   bash make_packages.sh BUILT.ucsys M1.ucsys OUT_DIR
# - r0_packed.ucsys:  the R0 box as the builder wrote it (r0_1x.toml; Packmol, not minimized), unchanged;
# - r0_m1start.ucsys: the same R0 package (topology, parameters, Drude sites) with the positions and cell of an
#   equilibrated M1 package of the same composition (m1_1x_s1, the NPT-mean-volume packing of V-2 1x). The atoms
#   are matched per molecule type by element and bond graph (`--match graph`), because PF6-'s atom order differs
#   between the two sources; every bond must lie within 0.02 nm of R0's r0 afterwards.
# The packages of 2026-12-12 were made by this study's former make_packages.py (git history, commit 06f74ff);
# `ucmd-build positions`, which replaced it (UnitcellMD #74), gives byte-identical positions (checked 2026-12-17).
# A Drude package holds no Drude positions (system-package.md §5.4): the run relaxes them at its start.
# Needs a builder with the command `positions` (set UCMD_BUILD). Idempotent.
set -euo pipefail
built=${1:?BUILT.ucsys}
m1=${2:?M1.ucsys}
out=${3:?OUT_DIR}
build=${UCMD_BUILD:-ucmd-builder/.venv/bin/ucmd-build}
mkdir -p "$out"
[ -d "$out/r0_packed.ucsys" ] || cp -r "$built" "$out/r0_packed.ucsys"
[ -d "$out/r0_m1start.ucsys" ] || "$build" positions "$built" --from "$m1" -o "$out/r0_m1start.ucsys" \
    --match graph --note "pol-chain smoke: the NPT-mean-volume packing of M1 (V-2 1x), because ucmd minimize refuses Drude packages"
