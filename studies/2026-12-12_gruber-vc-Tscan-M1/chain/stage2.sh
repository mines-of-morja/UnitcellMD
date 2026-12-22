#!/usr/bin/env bash
# NVT chain for the M1 T-scan (queue command job, gpu-hip-mixed). From the UnitcellMD root:
#   bash studies/2026-12-12_gruber-vc-Tscan-M1/chain/stage2.sh
# As ../../2026-12-03_gruber-ecdmcemc-vc-25C/chain/stage2.sh, per temperature T0 in {-20, 0, 45} C:
# 1. package the NPT run at the mean volume of its last 500 ps;
# 2. dT_half (ADR 0020): 20 ps NHC at T0 with forces every 0.1 ps (dthalf.py, skip 5 ps);
# 3. write the NVT study with T_set = T0 - (2/3) dT_half and submit only its three diagonal runs (p0).
# Restartable: finished parts are skipped.
set -euo pipefail
W="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"
NPT="$W/studies/2026-12-12_gruber-vc-Tscan-M1"
NVT="$W/studies/2026-12-13_gruber-vc-nvt-Tscan-M1"
ENG="$W/ucmd-engine-consist"   # writes forces into the trajectory
UCMD="$ENG/target/release/ucmd"
PY="$W/ucmd-analysis/.venv/bin/python"
export HDF5_USE_FILE_LOCKING=FALSE
tcs=(); runs=(); pairs=()
for TC in -20 0 45; do
  T0=$("$PY" -c "print(repr($TC + 273.15))")
  tag=$( [ "$TC" -lt 0 ] && echo "m${TC#-}" || echo "$TC" )
  run="$NPT/runs/gruber_vc_s1/T${TC}C"
  pkg="$NVT/packages/gruber_vc_T${tag}.ucsys"
  [ -e "$pkg" ] || "$PY" "$W/tools/study/package_from_run.py" "$run" "$pkg"
  d="$NPT/chain/dt/T${tag}"; mkdir -p "$d"
  relpkg=$(python3 -c "import os,sys; print(os.path.relpath(sys.argv[1], sys.argv[2]))" "$pkg" "$d")
  has_forces() { "$PY" -c "import h5py,sys; sys.exit(0 if 'force' in h5py.File(sys.argv[1])['particles/all'] else 1)" "$1" 2>/dev/null; }
  if ! has_forces "$d/out/trajectory.h5" || [ "$(tail -1 "$d/out/thermo.tsv" | cut -f1)" -lt 20000 ]; then
    rm -rf "$d/out"
    cat > "$d/run.toml" <<TOML
spec_version = "0.1.0"
system = "$relpkg"
title = "dT_half measurement at $TC C"

[run]
integrator = "velocity-verlet"
timestep_fs = 1.0
steps = 20000
seed = $((20261320 + TC))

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
  "$PY" "$NPT/chain/dthalf.py" 1.0 5 "$d/out/trajectory.h5" > "$d/dthalf.json"
  dT=$("$PY" -c "import json;print(repr(json.load(open('$d/dthalf.json'))['dT_half_K']))")
  tset=$("$PY" -c "print(repr($T0 - (2.0/3.0)*$dT))")
  tc=$("$PY" -c "print(repr($tset - 273.15))")
  echo "T0 $T0 K, dT_half $dT K, T_set $tset K"
  tcs+=("$tc")
  runs+=("gruber_vc_T${tag}/T$("$PY" -c "print(f'{$tc:g}')")C")
  pairs+=("{\"package\": \"gruber_vc_T${tag}\", \"T0_K\": $T0, \"dT_half_K\": $dT, \"T_set_K\": $tset}")
done
list=$(IFS=,; echo "${tcs[*]}" | sed 's/,/, /g')
sed "s/@TC@/$list/" "$NVT/study.toml.in" > "$NVT/study.toml"
(IFS=,; echo "[${pairs[*]}]") > "$NVT/temperatures.json"
python3 "$W/tools/study/ucmd_study.py" plan "$NVT"
echo "diagonal runs: ${runs[*]}"
python3 "$W/tools/queue/ucmd_queue.py" submit study 2026-12-13_gruber-vc-nvt-Tscan-M1 --needs gpu-hip-mixed --priority 0 \
  --runs "${runs[@]}" --as main-session --title "Gruber VC NVT 20 ns at -20/0/45 C (M1, ADR 0020 target)"
