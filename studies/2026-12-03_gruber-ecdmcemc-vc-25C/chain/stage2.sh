#!/usr/bin/env bash
# Chain step 2 (queue command job, gpu-hip-mixed, after the NPT study job). From the UnitcellMD root:
#   bash studies/2026-12-03_gruber-ecdmcemc-vc-25C/chain/stage2.sh
# 1. package each NPT replica at the mean volume of its last 500 ps (tools/study/package_from_run.py);
# 2. dT_half (ADR 0020): 20 ps NHC run per replica at T0 with forces every 0.1 ps, pooled with dthalf.py (skip 5 ps);
# 3. NVT study folder with the thermostat target T_set = T0 - (2/3) dT_half (the study driver sets the thermostat and
#    velocity temperature from scan.temperature_C, so that is set to T_set - 273.15), then submit it (p10).
# Restartable: finished parts are skipped. Analysis later uses T0 = 298.15 K, never T_set.
set -euo pipefail
W="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"
NPT="$W/studies/2026-12-03_gruber-ecdmcemc-vc-25C"
NVT="$W/studies/2026-12-03_gruber-vc-nvt-25C"
# the dT_half run needs forces in the trajectory: the engine of V-3 (ucmd-engine-consist) writes them, the older scan build does not
ENG="$W/ucmd-engine-consist"
UCMD="$ENG/target/release/ucmd"
PY="$W/ucmd-analysis/.venv/bin/python"
export HDF5_USE_FILE_LOCKING=FALSE
T0=298.15
mkdir -p "$NVT/packages" "$NPT/chain/dt"
for k in 1 2 3; do
  run="$NPT/runs/gruber_vc_s$k/T25C"
  pkg="$NVT/packages/gruber_vc_s$k.ucsys"
  [ -d "$pkg" ] || [ -f "$pkg" ] || "$PY" "$W/tools/study/package_from_run.py" "$run" "$pkg"
  d="$NPT/chain/dt/s$k"
  mkdir -p "$d"
  relpkg=$(python3 -c "import os,sys; print(os.path.relpath(sys.argv[1], sys.argv[2]))" "$pkg" "$d")  # run.toml paths must be relative
  has_forces() { "$PY" -c "import h5py,sys; sys.exit(0 if 'force' in h5py.File(sys.argv[1])['particles/all'] else 1)" "$1" 2>/dev/null; }
  if ! has_forces "$d/out/trajectory.h5" || [ "$(tail -1 "$d/out/thermo.tsv" | cut -f1)" -lt 20000 ]; then
    rm -rf "$d/out"
    cat > "$d/run.toml" <<TOML
spec_version = "0.1.0"
system = "$relpkg"
title = "dT_half measurement, replica $k"

[run]
integrator = "velocity-verlet"
timestep_fs = 1.0
steps = 20000
seed = $((20261220 + k))

[velocities]
generate = "maxwell-boltzmann"
temperature_K = $T0

[momentum]
remove_com_every = 100

[thermostat]
kind = "nose-hoover-chain"
temperature_K = $T0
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
every = 100

[output.trajectory]
file = "trajectory.h5"
every = 100
precision = "float32"
forces = true

[output.checkpoint]
file = "checkpoint.ucchk"
every = 20000
TOML
    printf '[executables]\nucmd-openmm = "%s"\n\n[backend]\nkind = "openmm"\nplatform = "HIP"\nprecision = "mixed"\n' \
      "$ENG/bridge/docker/ucmd-openmm-docker-hip.sh" > "$d/machine.toml"
    [ -x "$UCMD" ] || { echo "no engine at $UCMD: the worktree ucmd-engine-consist is gone;" \
      "point ENG at a build that writes forces" >&2; exit 2; }
    (cd "$d" && UCMD_MACHINE_PROFILE="$d/machine.toml" "$UCMD" run run.toml > run.log 2>&1) ||
      { echo "the engine failed in $d; end of its run.log:" >&2; tail -20 "$d/run.log" >&2; exit 1; }
  fi
done
"$PY" "$NPT/chain/dthalf.py" 1.0 5 "$NPT"/chain/dt/s?/out/trajectory.h5 > "$NPT/chain/dthalf.json"
cat "$NPT/chain/dthalf.json"
dT=$("$PY" -c "import json;print(repr(json.load(open('$NPT/chain/dthalf.json'))['dT_half_K']))")
tset=$("$PY" -c "print(repr($T0 - (2.0/3.0)*$dT))")
tc=$("$PY" -c "print(repr($tset - 273.15))")
echo "T0 $T0 K, dT_half $dT K, T_set $tset K (scan.temperature_C $tc)"
sed "s/@TC@/$tc/" "$NVT/study.toml.in" > "$NVT/study.toml"
printf '{"T0_K": %s, "dT_half_K": %s, "T_set_K": %s}\n' "$T0" "$dT" "$tset" > "$NVT/temperatures.json"
python3 "$W/tools/queue/ucmd_queue.py" submit study 2026-12-03_gruber-vc-nvt-25C --needs gpu-hip-mixed --priority 10 \
  --as gruber-electrolyte --title "Gruber VC NVT 20 ns x3 (ADR 0020 target)"
