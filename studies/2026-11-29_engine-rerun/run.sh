#!/usr/bin/env bash
# Step 2 of the rerun (README.md): original runs again on engine main. Usage: run.sh SET
# (t2 | pilot | solvents | ec | npt1M | wu). Safe to start again: finished runs are skipped, a stopped run
# continues from its checkpoint. A stop signal is passed on to the engine, which writes its checkpoint.
set -uo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
STUDIES="$(dirname "$HERE")"
UCMD="$HOME/.cache/ucmd-rerun/ucmd"
precision=mixed
case "${1:-}" in
    t2) study=2026-11-21_trial-t2-ec-model-1M
        runs="t2_m0_s1/T20C t2_m0_s2/T20C t2_m0_s3/T20C t2_m1_s1/T20C t2_m1_s2/T20C t2_m1_s3/T20C" ;;
    pilot) study=2026-11-19_transport-pilot; runs="ec-emc_3-7w_1.0M/T20C" ;;
    solvents) study=2026-11-17_solvent-densities-tail-on
        runs=$(for s in dmc ec emc mp pc; do echo "${s}_pure/T25C ${s}_pure/T40C"; done) ;;
    ec) study=2026-11-20_ec-opls-test; runs="ec_ligpargen_1000/T39C ec_oplsaa_1000/T39C" ;;
    npt1M) study=2026-11-17_electrolyte-npt-gpu; runs="ec-emc_3-7w_1.0M/T20C" ;;
    wu) study=2026-11-20_water-spcfw-wu; runs="spcfw_512/T25.01C"; precision=double ;;
    *) echo "usage: run.sh t2|pilot|solvents|ec|npt1M|wu" >&2; exit 2 ;;
esac
export UCMD_MACHINE_PROFILE="$HOME/.config/ucmd/machine-gpu-$precision-rerun.toml"
child=
stopped=
trap 'stopped=1; [ -n "$child" ] && kill -TERM "$child" 2> /dev/null' TERM INT
for r in $runs; do
    src="$STUDIES/$study/runs/$r"
    d="$HERE/runs/$study/$r"
    steps=$(sed -n 's/^steps = //p' "$src/run.toml")
    if grep -q "^$steps	" "$d/out/thermo.tsv" 2> /dev/null; then
        echo "$r: done, skipped"; continue
    fi
    restart=()
    if [ -f "$d/out/checkpoint.ucchk" ] && [ -f "$d/run.toml" ]; then
        restart=(--restart out/checkpoint.ucchk)
    else
        rm -rf "$d" && mkdir -p "$d"
        sys=$(sed -n 's/^system = "\(.*\)"$/\1/p' "$src/run.toml")
        sys=$(realpath --relative-to="$d" "$(cd "$src" && realpath "$sys")")
        sed -e "s#^system = .*#system = \"$sys\"#" "$src/run.toml" > "$d/run.toml"
    fi
    echo "$(date -u +%FT%TZ) $study/$r: $($UCMD --version) ${restart[*]}"
    (cd "$d" && nice -n 10 "$UCMD" run run.toml "${restart[@]}" >> run.log 2>&1) &
    child=$!
    wait "$child"; code=$?
    while kill -0 "$child" 2> /dev/null; do wait "$child"; code=$?; done
    child=
    [ -n "$stopped" ] && exit 143
    [ "$code" -eq 0 ] || { echo "$r: engine exit $code; see $d/run.log"; exit 1; }
done
