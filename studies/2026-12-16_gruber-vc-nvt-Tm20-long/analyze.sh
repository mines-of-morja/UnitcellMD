#!/usr/bin/env bash
# Analysis of the 100 ns run (README "Analysis and criterion"), then the transport set of the 20 ns runs of
# ../2026-12-13_gruber-vc-nvt-Tscan-M1/analyze_nvt.sh with the same settings (skip 500 ps, 5 blocks, fit
# window 0.1–0.5, structure stride 10, always at T₀). T_com is not here: the trajectory has no velocities
# (#117); the separate T_com check writes its own result.
#
#     bash studies/2026-12-16_gruber-vc-nvt-Tm20-long/analyze.sh [CHECKOUT]
#
# CHECKOUT (default: the current directory) is the UnitcellMD checkout that holds the study's runs and the
# ucmd-analysis venv; the scripts come from the folder of this file. Results go next to the runs, into
# result/ of the folder that runs/ resolves to (the Linux disk), never onto the data disk.
# Every output is written to a temporary name and renamed only when its command succeeded, so a rerun skips what
# is complete and redoes the rest. Exit 0 only if the run is complete and every command succeeded.
set -euo pipefail
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "${1:-.}"
export HDF5_USE_FILE_LOCKING=FALSE
S=studies/2026-12-16_gruber-vc-nvt-Tm20-long
REF=studies/2026-12-03_gruber-vc-nvt-25C
PY=ucmd-analysis/.venv/bin/python
UA=ucmd-analysis/.venv/bin/ucmd-analyze
RUN="$S/runs/gruber_vc_Tm20_long/T-23.0163C"
T0=253.15
traj="$RUN/out/trajectory.h5"
OUT="$(cd "$S/runs" && pwd -P)/../result"
mkdir -p "$OUT"
echo "start $(date -Is); results in $OUT"

# The run must be complete: study status done with exit 0, and a position frame at every step s with
# s % every == 0 up to steps // every * every (the rule of tools/study/run_complete.py, #120). run_complete.py
# itself is not used: it also requires the velocity group that run.toml asks for, which this engine build never
# wrote (#117), so it would call the run failed although its positions are complete.
python3 - "$RUN" <<'PY'
import json, subprocess, sys, tomllib
from pathlib import Path
run = Path(sys.argv[1])
st = json.loads((run / "status.json").read_text())
cfg = tomllib.loads((run / "run.toml").read_text())
steps, every = cfg["run"]["steps"], cfg["output"]["trajectory"]["every"]
code = ("import h5py, numpy, sys; s = h5py.File(sys.argv[1], 'r')['particles/all/position/step'][()]; "
        "print(len(s), int(s[0]), int(s[-1]), int(numpy.all(numpy.diff(s) == sys.argv[2])))".replace("sys.argv[2]", str(every)))
out = subprocess.run(["ucmd-analysis/.venv/bin/python", "-c", code, str(run / "out" / "trajectory.h5")],
                     capture_output=True, text=True, check=True).stdout.split()
n, first, last, even = (int(x) for x in out)
want = steps // every + 1
print(f"status {st['state']}, exit {st.get('exit')}; {n} frames, steps {first}..{last}, evenly spaced {bool(even)};"
      f" expected {want} frames up to {steps // every * every}")
ok = st["state"] == "done" and st.get("exit") == 0 and n == want and first == 0 and last == steps // every * every and even
sys.exit(0 if ok else 1)
PY

step() {  # step OUTFILE COMMAND...: run COMMAND > OUTFILE.tmp, keep it only on success
    local f=$1
    shift
    [ -s "$f" ] && { echo "== kept $(basename "$f")"; return 0; }
    echo "== $(basename "$f") $(date -Is)"
    "$@" > "$f.tmp" 2> "${f%.*}.err"
    mv "$f.tmp" "$f"
}
# the README's criterion
[ -s "$OUT/msd_beta.json" ] || {
    echo "== msd_beta.json $(date -Is)"
    $PY "$here/analyze_msd.py" "$traj" --temperature-K $T0 --out "$OUT/msd_beta.json.tmp"
    mv "$OUT/msd_beta.json.tmp" "$OUT/msd_beta.json"
}
# the transport set of the 20 ns runs (its validity follows the verdict in msd_beta.json)
for q in formal scaled; do
    step "$OUT/transport_Tm20_long_$q.txt" $UA transport "$traj" --skip-ps 500 --temperature-K $T0 --blocks 5 --charges $q
done
step "$OUT/stefan_maxwell6_Tm20_long.json" $UA stefan-maxwell "$traj" --skip-ps 500 --temperature-K $T0 --blocks 5
step "$OUT/stefan_maxwell_Tm20_long.json" $UA stefan-maxwell "$traj" --skip-ps 500 --temperature-K $T0 --blocks 5 \
    --merge solvent=EC,DMC,EMC,VC
[ -s "$OUT/structure_Tm20_long.json" ] || {
    echo "== structure_Tm20_long.json $(date -Is)"
    $PY "$REF/analyze_structure.py" "$RUN" "$OUT/structure_Tm20_long.json.tmp" --stride 10 --skip-ps 500
    mv "$OUT/structure_Tm20_long.json.tmp" "$OUT/structure_Tm20_long.json"
}
echo "done $(date -Is)"
