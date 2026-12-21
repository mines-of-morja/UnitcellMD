#!/usr/bin/env bash
# One Green–Kubo viscosity run of this study (README §3) as a queue command job, from the UnitcellMD root:
#     bash studies/2026-12-16_gruber-vc-viscosity-gk-T/run.sh T25_s1        # T25_s1..3, T45_s1..3, T0_s1..3
# The script of ../2026-12-08_gruber-vc-viscosity-gk with a temperature in the run name; the physics input is the same.
# Restartable: a paused or requeued job continues from its checkpoint. A finished run exits 0 at once.
set -euo pipefail
RUN=${1:?usage: run.sh T25_s1|T45_s1|T0_s1 ...}
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
W="$(cd "$HERE/../.." && pwd)"
ENGINE="$W/ucmd-engine"
LIMIT_S=${LIMIT_S:-64800}
case "$RUN" in
  T25_s[123]) steps=1000000; base=20261620 ;;
  T45_s[123]) steps=1000000; base=20261640 ;;
  T0_s[123])  steps=2000000; base=20261600 ;;
  *) echo "unknown run $RUN" >&2; exit 2 ;;
esac
tag=${RUN%_s?}
SMOKE=${VISC_SMOKE:-}              # VISC_SMOKE=1: 6 steps on OpenMM's CPU platform in runs/smoke-RUN (plumbing only)
[ -z "$SMOKE" ] || steps=6
# ADR 0020: T_set = T0 - (2/3) dT_half, the targets of the transport runs at the same temperature
read -r t0 temp < <(python3 -c "import json,sys; d=json.load(open(sys.argv[1]))[sys.argv[2]]; print(repr(d['T0_K']), repr(d['T_set_K']))" \
  "$HERE/temperatures.json" "$tag")
seed=$((base + ${RUN: -1}))
if [ -n "$(git -C "$ENGINE" status --porcelain -- bridge crates)" ]; then
  echo "the engine has uncommitted changes in bridge/ or crates/; refusing to run" >&2
  exit 2
fi
d="$HERE/runs/${SMOKE:+smoke-}$RUN"
mkdir -p "$d"
# thermo has a row every 3 steps, counted from 0: the last row of a complete run is the largest multiple of 3 below
# `steps` (999999 of 1000000, but 1999998 of 2000000)
last_row=$(((steps - 1) / 3 * 3))
if [ -f "$d/out/thermo.tsv" ] && [ "$(tail -1 "$d/out/thermo.tsv" | cut -f1)" -ge "$last_row" ]; then
  echo "$RUN: already done"; exit 0
fi
cat > "$d/run.toml" <<TOML
spec_version = "0.1.1"
system = "../../packages/$RUN.ucsys"
title = "2026-12-16_gruber-vc-viscosity-gk-T: $RUN"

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
every = 3
pressure_tensor = true

[output.trajectory]
file = "trajectory.h5"
every = 1000
precision = "float32"
velocities = true

[output.checkpoint]
file = "checkpoint.ucchk"
every = 30000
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
printf '{"T0_K": %s, "T_set_K": %s}\n' "$t0" "$temp" > "$d/temperatures.json"
args=()
if [ -f "$d/out/checkpoint.ucchk" ]; then
  args=(--restart out/checkpoint.ucchk)
elif [ -d "$d/out" ]; then
  mv "$d/out" "$d/out-aborted-$(date +%s)"   # stopped before its first checkpoint: start again
fi
echo "$RUN: $(date -Is) start ${args[*]:-fresh}"
status=0
(cd "$d" && UCMD_MACHINE_PROFILE="$d/machine.toml" \
  timeout --signal=TERM --kill-after=180 "$LIMIT_S" "$ENGINE/target/release/ucmd" run run.toml "${args[@]}" \
  >> run.log 2>&1) || status=$?
tail -2 "$d/run.log"
last=$(tail -1 "$d/out/thermo.tsv" | cut -f1)
echo "$RUN: $(date -Is) exit $status, last step $last of $steps"
if [ "$last" -ge "$last_row" ]; then
  echo "$RUN: done"
  exit 0
fi
# unfinished (time limit, error): not "done". A paused job is requeued by the worker; a failed one needs a look.
[ "$status" -ne 0 ] || status=1
exit "$status"
