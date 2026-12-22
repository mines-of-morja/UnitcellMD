#!/usr/bin/env bash
# ADR 0020 check for the Gruber VC NVT target: 1 ns NVT of replica K (argument, default 1; replica 1 writes tcom.json as before) with the same thermostat target (T_set from
# studies/2026-12-03_gruber-vc-nvt-25C/temperatures.json), velocities stored every 0.5 ps, T_com against T0 = 298.15 K.
# The NVT study's own runs have no velocities (the queue's engine build ignores output.trajectory.velocities), so this
# uses ucmd-engine-consist like chain/stage2.sh. Queue command job (gpu-hip-mixed), from the UnitcellMD root.
set -euo pipefail
W="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"
NPT="$W/studies/2026-12-03_gruber-ecdmcemc-vc-25C"
NVT="$W/studies/2026-12-03_gruber-vc-nvt-25C"
ENG="$W/ucmd-engine-consist"
PY="$W/ucmd-analysis/.venv/bin/python"
export HDF5_USE_FILE_LOCKING=FALSE
k=${1:-1}
sfx=""; [ "$k" = 1 ] || sfx="_s$k"
d="$NPT/chain/tcom$sfx"
mkdir -p "$d"
tset=$("$PY" -c "import json;print(repr(json.load(open('$NVT/temperatures.json'))['T_set_K']))")
rel=$("$PY" -c "import os,sys;print(os.path.relpath(sys.argv[1],sys.argv[2]))" "$NVT/packages/gruber_vc_s$k.ucsys" "$d")
if [ ! -f "$d/out/trajectory.h5" ] || [ "$(tail -1 "$d/out/thermo.tsv" | cut -f1)" -lt 1000000 ]; then
  rm -rf "$d/out"
  cat > "$d/run.toml" <<TOML
spec_version = "0.1.0"
system = "$rel"
title = "ADR 0020 T_com check, Gruber VC replica $k"

[run]
integrator = "velocity-verlet"
timestep_fs = 1.0
steps = 1000000
seed = $((20261240 + k - 1))

[velocities]
generate = "maxwell-boltzmann"
temperature_K = $tset

[momentum]
remove_com_every = 100

[thermostat]
kind = "nose-hoover-chain"
temperature_K = $tset
tau_ps = 0.1
chain_length = 3

[[providers]]
kind = "force-field"
cutoff_nm = 1.4
coulomb = "pme"
ewald_tolerance = 1e-5
dispersion_correction = true

[output]
directory = "out"

[output.thermo]
file = "thermo.tsv"
every = 500

[output.trajectory]
file = "trajectory.h5"
every = 500
precision = "float32"
velocities = true

[output.checkpoint]
file = "checkpoint.ucchk"
every = 250000
TOML
  printf '[executables]\nucmd-openmm = "%s"\n\n[backend]\nkind = "openmm"\nplatform = "HIP"\nprecision = "mixed"\n' \
    "$ENG/bridge/docker/ucmd-openmm-docker-hip.sh" > "$d/machine.toml"
  [ -x "$ENG/target/release/ucmd" ] || { echo "no engine at $ENG/target/release/ucmd: the worktree ucmd-engine-consist is gone;" \
      "point ENG at a build that writes velocities" >&2; exit 2; }
  (cd "$d" && UCMD_MACHINE_PROFILE="$d/machine.toml" "$ENG/target/release/ucmd" run run.toml > run.log 2>&1) ||
    { echo "the engine failed in $d; end of its run.log:" >&2; tail -20 "$d/run.log" >&2; exit 1; }
fi
"$PY" "$NPT/chain/tcom_check.py" "$d/out/trajectory.h5" 100 > "$NPT/chain/tcom$sfx.json"
cat "$NPT/chain/tcom$sfx.json"
