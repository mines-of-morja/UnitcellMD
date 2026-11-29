#!/usr/bin/env bash
# Step 1 of the rerun (README.md): the first 20 ps of three original GPU runs, on the old and the new
# code. Usage: run.sh mixed | double. Safe to start again: a finished run (thermo row of step 20000)
# is skipped. A stop signal is passed on to the engine, which writes its checkpoint and ends.
set -uo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
STUDIES="$(dirname "$HERE")"
STEPS=20000
case "${1:-}" in
    mixed) CASES="m1_1M emc" ;;
    double) CASES="water" ;;
    *) echo "usage: run.sh mixed|double" >&2; exit 2 ;;
esac
origin() {
    case "$1" in
        m1_1M) echo "2026-11-24_parameter-sensitivity-1M/runs/base_s1/T20C" ;;
        emc) echo "2026-11-25_timestep-emc-1fs/runs/emc_500_s1/T25C" ;;
        water) echo "2026-11-25_water-npt-gpu/runs/spcfw_512_s1/T25.01C" ;;
    esac
}
child=
trap '[ -n "$child" ] && kill -TERM "$child" 2> /dev/null' TERM INT
for c in $CASES; do
    src="$STUDIES/$(origin "$c")"
    for arm in old new; do
        if [ "$arm" = old ]; then ucmd="$HOME/.cache/ucmd-scan/ucmd"; tag=scan; else ucmd="$HOME/.cache/ucmd-rerun/ucmd"; tag=rerun; fi
        d="$HERE/runs/$c/$arm"
        if grep -q "^$STEPS	" "$d/out/thermo.tsv" 2> /dev/null; then
            echo "$c/$arm: done, skipped"; continue
        fi
        rm -rf "$d" && mkdir -p "$d"
        # the original run.toml: same seed and settings; the original package (path relative to this
        # run folder, as the spec requires), 20 000 steps, a trajectory frame and a checkpoint at the end
        sys=$(sed -n 's/^system = "\(.*\)"$/\1/p' "$src/run.toml")
        sys=$(realpath --relative-to="$d" "$(cd "$src" && realpath "$sys")")
        sed -e "s#^system = .*#system = \"$sys\"#" -e "s/^steps = .*/steps = $STEPS/" \
            -e '/^\[output.trajectory\]/,/^\[/ s/^every = .*/every = 20000/' \
            -e '/^\[output.checkpoint\]/,/^\[/ s/^every = .*/every = 20000/' \
            -e "s/^title = .*/title = \"engine-reproduction $c $arm\"/" "$src/run.toml" > "$d/run.toml"
        echo "$(date -u +%FT%TZ) $c/$arm: $($ucmd --version)"
        (cd "$d" && UCMD_MACHINE_PROFILE="$HOME/.config/ucmd/machine-gpu-$1-$tag.toml" \
            nice -n 10 "$ucmd" run run.toml > run.log 2>&1) &
        child=$!
        wait "$child"; code=$?
        while kill -0 "$child" 2> /dev/null; do wait "$child"; code=$?; done
        child=
        [ "$code" -eq 0 ] || { echo "$c/$arm: engine exit $code; see $d/run.log"; exit 1; }
    done
done
