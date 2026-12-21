#!/usr/bin/env bash
# ADR 0020 T_com check per temperature, as studies/2026-12-03_gruber-ecdmcemc-vc-25C/chain/tcom_check.sh did at 25 °C:
# 1 ns NVT of the package with the study's thermostat target T_set (temperatures.json), velocities every 0.5 ps,
# T_com against T0. The production runs have no velocities (the queue's engine build ignores
# output.trajectory.velocities), so this uses the ucmd-engine main build (d4aefdc; it contains 36b2837, the
# ucmd-engine-consist build used at 25 °C, whose worktree was removed by 2026-12-15). Queue command job (gpu-hip-mixed), from the
# UnitcellMD root. Argument: the package name (gruber_vc_Tm20 | gruber_vc_T0 | gruber_vc_T45).
set -euo pipefail
W="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"
S="$W/studies/2026-12-13_gruber-vc-nvt-Tscan-M1"
ENG="$W/ucmd-engine"
PY="$W/ucmd-analysis/.venv/bin/python"
export HDF5_USE_FILE_LOCKING=FALSE
pkg=$1
tag=${pkg#gruber_vc_}
d="$S/chain/tcom_$tag"
mkdir -p "$d" "$S/result"
read -r tset t0 < <("$PY" -c "import json,sys
for r in json.load(open(sys.argv[1])):
    if r['package'] == sys.argv[2]: print(repr(r['T_set_K']), repr(r['T0_K']))" "$S/temperatures.json" "$pkg")
seed=$((20261250 + $(echo "Tm20 T0 T45" | tr ' ' '\n' | grep -nx "$tag" | cut -d: -f1)))
if [ ! -f "$d/out/trajectory.h5" ] || [ "$(tail -1 "$d/out/thermo.tsv" | cut -f1)" -lt 1000000 ]; then
  rm -rf "$d/out"
  cat > "$d/run.toml" <<TOML
spec_version = "0.1.0"
system = "../../packages/$pkg.ucsys"
title = "ADR 0020 T_com check, Gruber VC M1, $pkg (T0 = $t0 K)"

[run]
integrator = "velocity-verlet"
timestep_fs = 1.0
steps = 1000000
seed = $seed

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
  (cd "$d" && UCMD_MACHINE_PROFILE="$d/machine.toml" "$ENG/target/release/ucmd" run run.toml > run.log 2>&1)
fi
"$PY" "$W/studies/2026-12-03_gruber-ecdmcemc-vc-25C/chain/tcom_check.py" "$d/out/trajectory.h5" 100 \
  > "$S/result/tcom_$tag.json"
"$PY" -c "import json,sys; d=json.load(open(sys.argv[1])); d['T0_K']=float(sys.argv[2]); d['T_set_K']=float(sys.argv[3])
json.dump(d, open(sys.argv[1], 'w'), indent=1)" "$S/result/tcom_$tag.json" "$t0" "$tset"
cat "$S/result/tcom_$tag.json"
