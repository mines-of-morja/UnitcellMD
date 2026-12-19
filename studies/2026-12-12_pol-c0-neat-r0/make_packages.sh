#!/usr/bin/env bash
# C0 stage 1 and arm L: the start packages (README §3.1). For each solvent:
#   1. the polarizable package from recipes/ (source opls-pol, ucmd-builder main from 27f25bb);
#   2. its fixed-charge twin: the same recipe with the source library/opls-aa-carbonates, which gives the same
#      packing (same seed, same templates) and the same bonded terms;
#   3. the twin minimized with `ucmd minimize` (FIRE to max |F| < 100 kJ/mol/nm): no engine minimizes a package
#      with Drude particles, and the packed box starts with LJ overlaps and bond strain (smoke test: 42 kbar,
#      the atoms at 600-800 K after 10 fs);
#   4. the polarizable package with the twin's minimized positions (`ucmd-build positions --match names`).
#      The packages of 2026-12-12 were made by the former tools/study/positions_from_package.py; the builder
#      command gives byte-identical positions (checked 2026-12-17, UnitcellMD #74).
# Intermediates stay in packages/twin/. Idempotent. Run from the workspace root, with a builder that has the
# source opls-pol and the command `positions` (ucmd-builder main from 27f25bb, plus the `positions` commit of
# #74) and an engine that reads spec 0.2.0 (ucmd-engine main from d852bf0):
#     UCMD_BUILD=/path/to/ucmd-build UCMD=/path/to/ucmd bash studies/2026-12-12_pol-c0-neat-r0/make_packages.sh
set -euo pipefail
study=studies/2026-12-12_pol-c0-neat-r0
build=${UCMD_BUILD:-ucmd-builder/.venv/bin/ucmd-build}
ucmd=${UCMD:?set UCMD to an engine that reads spec 0.2.0 (ucmd-engine main from d852bf0)}
if ! "$build" sources | grep -q '^opls-pol '; then
    echo "$build has no source opls-pol (ucmd-builder main from 27f25bb); set UCMD_BUILD" >&2
    exit 1
fi
if ! "$build" positions --help > /dev/null 2>&1; then
    echo "$build has no command positions (UnitcellMD #74); set UCMD_BUILD" >&2
    exit 1
fi
twin="$study/packages/twin"
mkdir -p "$twin"
for s in ec emc dmc; do
    pkg="$study/packages/${s}_200.ucsys"
    if [ -d "$pkg" ]; then
        echo "$pkg exists, kept"
        continue
    fi
    [ -d "$twin/${s}_pol.ucsys" ] || "$build" build "$study/recipes/${s}_200.toml" -o "$twin/${s}_pol.ucsys"
    sed 's/^source = "opls-pol"$/source = "library"\nset = "opls-aa-carbonates"/' \
        "$study/recipes/${s}_200.toml" > "$twin/${s}_twin.toml"
    grep -q '^set = "opls-aa-carbonates"$' "$twin/${s}_twin.toml"
    [ -d "$twin/${s}_twin.ucsys" ] || "$build" build "$twin/${s}_twin.toml" -o "$twin/${s}_twin.ucsys"
    cat > "$twin/${s}_minimize.toml" <<EOF
spec_version = "0.2.0"
system = "${s}_twin.ucsys"
title = "C0: minimization of the fixed-charge twin of ${s}_200"

[run]
integrator = "velocity-verlet"
timestep_fs = 1.0
steps = 0
seed = 1

[[providers]]
kind = "force-field"
cutoff_nm = 1.2
coulomb = "pme"
ewald_tolerance = 1e-5
dispersion_correction = true
neighbor_skin_nm = 0.1
EOF
    if [ ! -d "$twin/${s}_twin_min.ucsys" ]; then
        (cd "$twin" && "$ucmd" minimize "${s}_minimize.toml" --out "${s}_twin_min.ucsys")
    fi
    "$build" positions "$twin/${s}_pol.ucsys" --from "$twin/${s}_twin_min.ucsys" -o "$pkg" --match names \
        --note "the fixed-charge twin (library/opls-aa-carbonates, same recipe and packing) minimized with ucmd minimize, because no engine minimizes Drude packages (C0 README §3.1)"
    "$build" check "$pkg"
done
