#!/usr/bin/env bash
# V-1: one Green–Kubo run of this study (README §3) as a queue command job, from the UnitcellMD root:
#     bash studies/2026-11-28_v1-viscosity-gk/run.sh m1_s1a        # emc_s1a ... emc_s1b, m1_s1a ... m1_s3b
# Uses the engine and bridge of the worktree ucmd-engine-visc (branch v1-bridge-pressure-tensor; the queue's study
# driver runs an engine without the bridge tensor) in the image ucmd-openmm:gfx906-hip, HIP mixed precision.
# Restartable: an unfinished run continues from its checkpoint. Each job stops gracefully after LIMIT_S seconds;
# then submit the same run again.
set -euo pipefail
RUN=${1:?usage: run.sh RUN}
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
W="$(cd "$HERE/../.." && pwd)"
ENGINE="$W/ucmd-engine-visc"
LIMIT_S=${LIMIT_S:-6900}   # 115 min: the queue's 2 h per job
case "$RUN" in
  emc_s[123][ab]) temp=298.15; steps=1000000 ;;
  m1_s[123][ab])  temp=293.15; steps=1500000 ;;
  *) echo "unknown run $RUN" >&2; exit 2 ;;
esac
SMOKE=${V1_SMOKE:-}                # V1_SMOKE=1: 8 steps on OpenMM's CPU platform in runs/smoke-RUN (plumbing only)
[ -z "$SMOKE" ] || steps=8
pkg="${RUN%?}"                     # emc_s1a -> emc_s1
seed=$((20261128 + $(printf '%d' "'${RUN: -1}") * 10 + ${RUN: -2:1}))
if [ -n "$(git -C "$ENGINE" status --porcelain -- bridge crates)" ]; then
  echo "the engine worktree has uncommitted changes in bridge/ or crates/; refusing to run" >&2
  exit 2
fi
d="$HERE/runs/${SMOKE:+smoke-}$RUN"
mkdir -p "$d"
cat > "$d/run.toml" <<TOML
spec_version = "0.1.1"
system = "../../packages/$pkg.ucsys"
title = "2026-11-28_v1-viscosity-gk: $RUN"

[run]
integrator = "velocity-verlet"
timestep_fs = 1.0
steps = $steps
seed = $seed

[velocities]
generate = "maxwell-boltzmann"
temperature_K = $temp

[momentum]
remove_com_every = 100

[thermostat]
kind = "nose-hoover-chain"
temperature_K = $temp
tau_ps = 1.0
chain_length = 3

[[providers]]
kind = "force-field"
cutoff_nm = 1.4
coulomb = "pme"
ewald_tolerance = 1e-05
dispersion_correction = true

[output]
directory = "out"

[output.thermo]
file = "thermo.tsv"
every = 4
pressure_tensor = true

[output.trajectory]
file = "trajectory.h5"
every = 10000
precision = "float32"

[output.checkpoint]
file = "checkpoint.ucchk"
every = 50000
TOML
cat > "$d/machine.toml" <<TOML
[executables]
ucmd-openmm = "$ENGINE/bridge/docker/ucmd-openmm-docker-hip.sh"

[backend]
kind = "openmm"
platform = "HIP"
precision = "mixed"
TOML
if [ -n "$SMOKE" ]; then
  printf '[executables]\nucmd-openmm = "%s"\n\n[backend]\nkind = "openmm"\nplatform = "CPU"\nprecision = "double"\n' \
    "$ENGINE/bridge/.venv/bin/ucmd-openmm" > "$d/machine.toml"
fi
git -C "$ENGINE" rev-parse HEAD >> "$d/engine_commits.txt"
args=()
if [ -f "$d/out/checkpoint.ucchk" ]; then
  args=(--restart out/checkpoint.ucchk)
fi
echo "$RUN: $(date -Is) start ${args[*]:-fresh}"
status=0
(cd "$d" && UCMD_MACHINE_PROFILE="$d/machine.toml" \
  timeout --signal=TERM --kill-after=180 "$LIMIT_S" "$ENGINE/target/release/ucmd" run run.toml "${args[@]}" \
  >> run.log 2>&1) || status=$?
tail -2 "$d/run.log"
last=$(tail -1 "$d/out/thermo.tsv" | cut -f1)
echo "$RUN: $(date -Is) exit $status, last step $last of $steps"
if [ "$last" -ge "$steps" ]; then
  echo "$RUN: done"
  exit 0
fi
[ "$status" -eq 124 ] || [ "$status" -eq 143 ] && { echo "$RUN: stopped at the time limit; submit again"; exit 0; }
exit "$status"
