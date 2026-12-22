#!/usr/bin/env bash
# SC-2 / A1.5 Q2: one segment of this study (README section 3) as a queue command job, from the workspace root:
#     bash ../UnitcellMD-wtsc2/studies/2026-12-07_sc2-a15-gk-velocities/run.sh nvt    # HIP mixed, Nose-Hoover chain
#     bash ../UnitcellMD-wtsc2/studies/2026-12-07_sc2-a15-gk-velocities/run.sh nve    # HIP double, no thermostat
#     bash ../UnitcellMD-wtsc2/studies/2026-12-07_sc2-a15-gk-velocities/run.sh nvt-long   # README section 8: 1.02 ns, frames every 10 fs
# The engine and bridge are those of ucmd-engine (main, which has SC-2: velocities and forces written by the bridge).
# The queue's study driver runs the scan's engine c2cc427, which predates SC-2 and does not write velocities, so this
# study pins its engine like V-1 did. Restartable from the checkpoint; stops gracefully after LIMIT_S seconds.
# Exit 0: complete; 3: stopped at the time limit, submit the same job again; 1: failed. The verdict is that of the
# shared check tools/study/run_complete.py (issue #120): engine exit status, every thermo row and trajectory frame.
# SMOKE=1: 10 steps on OpenMM's CPU platform in runs/smoke-SEGMENT (plumbing only, no result).
set -euo pipefail
SEG=${1:?usage: run.sh nvt|nve|nvt-long}
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ENGINE="$PWD/ucmd-engine"
CHECK="$HERE/../../tools/study/run_complete.py"
LIMIT_S=${LIMIT_S:-6900}   # 115 min: the queue's 2 h per job
STEPS=225000               # 225 ps at 1 fs; the first 20 ps are skipped (README section 3)
SEED=20261207              # the same for both segments: the same start state
every=5                    # trajectory frame every 5 steps (5 fs)
case "$SEG" in
  nvt) precision=mixed ;;
  nve) precision=double ;;
  nvt-long) precision=mixed; STEPS=1020000; every=10 ;;   # README section 8: only the length and the frame interval change
  *) echo "unknown segment $SEG" >&2; exit 2 ;;
esac
if [ ! -x "$ENGINE/target/release/ucmd" ]; then
  echo "run from the workspace root (no $ENGINE/target/release/ucmd)" >&2
  exit 2
fi
# the engine must contain SC-2 (2a4cc49), be clean in bridge/ and crates/, and the binary must match that code
git -C "$ENGINE" merge-base --is-ancestor 2a4cc49 HEAD || { echo "engine HEAD lacks SC-2 (2a4cc49)" >&2; exit 2; }
if [ -n "$(git -C "$ENGINE" status --porcelain -- bridge crates)" ]; then
  echo "the engine has uncommitted changes in bridge/ or crates/; refusing to run" >&2
  exit 2
fi
binhash=$("$ENGINE/target/release/ucmd" --version | sed -n 's/.*(\([0-9a-f]*\)).*/\1/p')
if [ -z "$binhash" ] || ! git -C "$ENGINE" diff --quiet "$binhash" HEAD -- bridge crates; then
  echo "the engine binary ($binhash) was not built from the code at HEAD; rebuild it" >&2
  exit 2
fi
pkg="$HERE/packages/m1_1x_s1_end.ucsys"
[ -d "$pkg" ] || { echo "no start package; run make_package.sh first" >&2; exit 2; }
SMOKE=${SMOKE:-}
steps=$STEPS
[ -z "$SMOKE" ] || steps=10
d="$HERE/runs/${SMOKE:+smoke-}$SEG"
mkdir -p "$d"
thermostat=""
if [ "$SEG" = nvt ] || [ "$SEG" = nvt-long ]; then
  # the production thermostat of V-2 1x and T3 (Nose-Hoover chain, tau 0.1 ps)
  thermostat=$'[thermostat]\nkind = "nose-hoover-chain"\ntau_ps = 0.1\nchain_length = 3\ntemperature_K = 293.15\n'
fi
cat > "$d/run.toml" <<TOML
spec_version = "0.1.0"
system = "../../packages/m1_1x_s1_end.ucsys"
title = "2026-12-07_sc2-a15-gk-velocities: $SEG"

[run]
integrator = "velocity-verlet"
timestep_fs = 1.0
steps = $steps
seed = $SEED

[velocities]
generate = "maxwell-boltzmann"
temperature_K = 293.15

[momentum]
remove_com_every = 100

$thermostat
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
every = 100

[output.trajectory]
file = "trajectory.h5"
every = $every
precision = "float32"
velocities = true

[output.checkpoint]
file = "checkpoint.ucchk"
every = 25000
TOML
if [ -z "$SMOKE" ] && python3 "$CHECK" "$d" > /dev/null; then
  echo "$SEG: already done"
  exit 0
fi
if [ -n "$SMOKE" ]; then
  printf '[executables]\nucmd-openmm = "%s"\n\n[backend]\nkind = "openmm"\nplatform = "CPU"\nprecision = "double"\n' \
    "$ENGINE/bridge/.venv/bin/ucmd-openmm" > "$d/machine.toml"
else
  printf '[executables]\nucmd-openmm = "%s"\n\n[backend]\nkind = "openmm"\nplatform = "HIP"\nprecision = "%s"\n' \
    "$ENGINE/bridge/docker/ucmd-openmm-docker-hip.sh" "$precision" > "$d/machine.toml"
fi
git -C "$ENGINE" rev-parse HEAD >> "$d/engine_commits.txt"
args=()
if [ -f "$d/out/checkpoint.ucchk" ]; then
  args=(--restart out/checkpoint.ucchk)
fi
echo "$SEG: $(date -Is) start ${args[*]:-fresh}"
status=0
# the study folder lies outside the workspace mount of the bridge container: mount it too
(cd "$d" && UCMD_MACHINE_PROFILE="$d/machine.toml" UCMD_OPENMM_MOUNTS="$HERE" \
  timeout --signal=TERM --kill-after=180 "$LIMIT_S" "$ENGINE/target/release/ucmd" run run.toml "${args[@]}" \
  >> run.log 2>&1) || status=$?
tail -2 "$d/run.log"
echo "$SEG: $(date -Is) engine exit $status"
python3 "$CHECK" "$d" --exit-status "$status"   # its exit code is the job's
