#!/usr/bin/env bash
# V-1: one Green–Kubo run of this study (README §3) as a queue command job, from the UnitcellMD root:
#     bash studies/2026-11-28_v1-viscosity-gk/run.sh m1_s1a        # emc_s1a ... emc_s1b, m1_s1a ... m1_s3b
# Uses the engine and bridge of the worktree ucmd-engine-visc (branch v1-bridge-pressure-tensor; the queue's study
# driver runs an engine without the bridge tensor) in the image ucmd-openmm:gfx906-hip, HIP mixed precision.
# Restartable: an unfinished run continues from its checkpoint. Each job stops gracefully after LIMIT_S seconds;
# then submit the same run again. Protocol as amended 2026-11-29 (README §3a): tensor every 2 fs; Nose-Hoover target
# T0 - (2/3) dT_half from V-3's prediction.json (ADR 0020); packages at the mean volume of SC-1's 0.5 fs NPT runs.
# Exit 0: complete; 3: stopped at the time limit, submit the same job again; 1: failed. The verdict is that of the
# shared check tools/study/run_complete.py (issue #120): engine exit status, every thermo row and trajectory frame.
set -euo pipefail
RUN=${1:?usage: run.sh RUN}
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
W="$(cd "$HERE/../.." && pwd)"
ENGINE="$W/ucmd-engine-visc"
LIMIT_S=${LIMIT_S:-6900}   # 115 min: the queue's 2 h per job
case "$RUN" in
  emc_s[123]a)   t0=298.15; key=emc; steps=600000 ;;
  m1_s[123][ab]) t0=293.15; key=1M;  steps=1000000 ;;
  *) echo "unknown run $RUN" >&2; exit 2 ;;
esac
# ADR 0020: the thermostat holds the on-step kinetic energy, so the target is T0 minus the slow-mode excess
# (2/3) dT_half of this system at 1 fs, as V-3 measured it (studies/2026-11-28_v3-thermo-consistency/prediction.json)
temp=$(python3 -c "import json,sys; p=json.load(open(sys.argv[1])); print(repr($t0 - p[sys.argv[2]]['1fs']['T_slow_minus_T_onstep_K (NHC, NVE)']))" \
  "$W/studies/2026-11-28_v3-thermo-consistency/prediction.json" "$key")
SMOKE=${V1_SMOKE:-}                # V1_SMOKE=1: 8 steps on OpenMM's CPU platform in runs/smoke-RUN (plumbing only)
[ -z "$SMOKE" ] || steps=8
pkg="${RUN%?}_0p5"                 # emc_s1a -> emc_s1_0p5 (the end of SC-1's 0.5 fs NPT run s1)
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
every = 2
pressure_tensor = true

[output.trajectory]
file = "trajectory.h5"
every = 1000
precision = "float32"
velocities = true

[output.checkpoint]
file = "checkpoint.ucchk"
every = 50000
TOML
if python3 "$W/tools/study/run_complete.py" "$d" > /dev/null; then
  echo "$RUN: already done"; exit 0
fi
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
printf '{"T0_K": %s, "T_set_K": %s}\n' "$t0" "$temp" > "$d/temperatures.json"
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
echo "$RUN: $(date -Is) engine exit $status"
python3 "$W/tools/study/run_complete.py" "$d" --exit-status "$status"   # its exit code is the job's
