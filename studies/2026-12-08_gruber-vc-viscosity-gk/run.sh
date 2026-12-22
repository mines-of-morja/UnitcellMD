#!/usr/bin/env bash
# One Green–Kubo viscosity run of this study (README §3) as a queue command job, from the UnitcellMD root:
#     bash studies/2026-12-08_gruber-vc-viscosity-gk/run.sh s1        # s1, s2, s3
# The protocol of V-1 (studies/2026-11-28_v1-viscosity-gk, README §3a) on the Gruber packages, with the pressure tensor
# every 3 fs instead of 2 (README §3). Engine and bridge: ucmd-engine main (bridge tensor merged in d4aefdc), image
# ucmd-openmm:gfx906-hip, HIP mixed precision. Restartable: an unfinished run continues from its checkpoint; each job
# stops gracefully after LIMIT_S seconds; submit it again to continue (LIMIT_S=0: no limit). A finished run exits 0 at
# once.
# Exit 0: complete; 3: stopped at the time limit, submit the same job again; 1: failed. The verdict is that of the
# shared check tools/study/run_complete.py (issue #120): engine exit status, every thermo row and trajectory frame.
set -euo pipefail
RUN=${1:?usage: run.sh s1|s2|s3}
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
W="$(cd "$HERE/../.." && pwd)"
ENGINE="$W/ucmd-engine"
LIMIT_S=${LIMIT_S:-7800}
case "$RUN" in s[123]) ;; *) echo "unknown run $RUN" >&2; exit 2 ;; esac
steps=1000000
SMOKE=${VISC_SMOKE:-}              # VISC_SMOKE=1: 6 steps on OpenMM's CPU platform in runs/smoke-RUN (plumbing only)
[ -z "$SMOKE" ] || steps=6
# ADR 0020: the target of the Gruber transport study (T0 - (2/3) dT_half, measured for this system at 1 fs)
temp=$(python3 -c "import json,sys; print(repr(json.load(open(sys.argv[1]))['T_set_K']))" \
  "$W/studies/2026-12-03_gruber-vc-nvt-25C/temperatures.json")
seed=$((20261208 + ${RUN:1:1}))
if [ -n "$(git -C "$ENGINE" status --porcelain -- bridge crates)" ]; then
  echo "the engine has uncommitted changes in bridge/ or crates/; refusing to run" >&2
  exit 2
fi
d="$HERE/runs/${SMOKE:+smoke-}$RUN"
mkdir -p "$d"
cat > "$d/run.toml" <<TOML
spec_version = "0.1.1"
system = "../../packages/gruber_vc_${RUN}_end.ucsys"
title = "2026-12-08_gruber-vc-viscosity-gk: $RUN"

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
printf '{"T0_K": 298.15, "T_set_K": %s}\n' "$temp" > "$d/temperatures.json"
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
