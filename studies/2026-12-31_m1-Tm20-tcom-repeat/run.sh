#!/usr/bin/env bash
# One repeat of the molecule-centre temperature check of M1 at -20 °C (README.md), 1 ns, about 20 min on the GPU.
#
#     bash <checkout>/studies/2026-12-31_m1-Tm20-tcom-repeat/run.sh SEED      # 20261401 | 20261402 | 20261403
#
# Queue command job (gpu-hip-mixed), started in the UnitcellMD root (its analysis environment is used). The run is the
# failed check of 2026-12-23 (job ecbc) again: same run.toml except for the seed, same package, engine binary, bridge
# and image. Every one of these is compared with a fixed checksum before the start; a difference stops the job (exit 2).
# The queue's own build of gpu-hip-mixed is not used: it writes no velocities (tools/queue/docs/agents.md, #117).
# Restartable: a complete run is not repeated, an incomplete one starts again from step 0.
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO="$(cd "$HERE/../.." && pwd)"
ROOT="${UCMD_WORKSPACE_ROOT:-$PWD}"                               # the UnitcellMD root, for ucmd-analysis/.venv
DATA="${UCMD_TCOM_DATA:-$HOME/ucmd-runs/2026-12-31_m1-Tm20-tcom-repeat}"  # runs, package and binary, on ext4
ENG="${UCMD_TCOM_BRIDGE:-$HOME/ucmd-issue-wt/engine-confirm-1231}"        # detached worktree of ucmd-engine
PY="$ROOT/ucmd-analysis/.venv/bin/python"
export HDF5_USE_FILE_LOCKING=FALSE

seed=${1:?usage: run.sh SEED}
case "$seed" in 20261401 | 20261402 | 20261403) ;; *) echo "seed $seed is not in the plan" >&2; exit 2 ;; esac

# --- the same inputs as the first check, or nothing ---
refuse() { echo "tcom-repeat: $1; not started" >&2; exit 2; }
pkg="$DATA/packages/gruber_vc_Tm20_long.ucsys"
sha256sum --check --quiet - <<SUMS || refuse "engine binary or package differs from the first check"
d2c8ec43bf55d88dfc59be55a60205ba9cf1581f96cebfbc2bb53aa6b6cc795a  $DATA/bin/ucmd
3f5d02a5c53deea74a4f5f6aac58a56ef11aa2a09a044d1b102fed02b6db6aec  $pkg/system.json
89aee3953d36691900eb16e0a24a2099e77dd9a6a39010678cdda2555560036c  $pkg/positions.npy
SUMS
[ "$(git -C "$ENG" rev-parse HEAD)" = a91ed6b7a778a74ef7032861a216a21124b913be ] || refuse "the bridge is not a91ed6b"
[ -z "$(git -C "$ENG" status --porcelain --untracked-files=no)" ] || refuse "the bridge worktree has changes"
image_id=$(docker image inspect -f '{{.Id}}' ucmd-openmm:gfx906-hip)
[ "$image_id" = sha256:b03b4b352e6d91f1a3afbedc05d32af19e81ee00f227c796e9c34b8ebb34be0b ] || refuse "another image"
[ -x "$PY" ] || refuse "no analysis environment under $ROOT"

# --- run.toml: the first check's file with another seed; "system" points to ../../packages in both ---
d="$DATA/runs/s$seed"
mkdir -p "$d"
sed "s/^seed = 20261318\$/seed = $seed/" "$HERE/run_first_check.toml" > "$d/run.toml"
[ "$(diff "$HERE/run_first_check.toml" "$d/run.toml" | grep -c '^>')" = 1 ] || refuse "run.toml must differ in one line"
printf '[executables]\nucmd-openmm = "%s"\n\n[backend]\nkind = "openmm"\nplatform = "HIP"\nprecision = "mixed"\n' \
  "$ENG/bridge/docker/ucmd-openmm-docker-hip.sh" > "$d/machine.toml"

if python3 "$REPO/tools/study/run_complete.py" "$d" > /dev/null; then
  echo "seed $seed: the run is complete already"
else
  rm -rf "$d/out"
  echo "seed $seed: start $(date -Is)"
  status=0
  # the bridge container sees the folder above the engine worktree and $PWD; the package needs the data folder too
  (cd "$d" && UCMD_MACHINE_PROFILE="$d/machine.toml" UCMD_OPENMM_MOUNTS="$DATA" "$DATA/bin/ucmd" run run.toml \
    > run.log 2>&1) || status=$?
  tail -5 "$d/run.log"
  echo "seed $seed: engine exit $status, $(date -Is)"
  python3 "$REPO/tools/study/run_complete.py" "$d" --exit-status "$status"
fi

# --- T_com with the script and the 100 ps skip of the first check ---
"$PY" "$REPO/studies/2026-12-03_gruber-ecdmcemc-vc-25C/chain/tcom_check.py" "$d/out/trajectory.h5" 100 > "$d/tcom.json"
cat "$d/tcom.json"
