#!/usr/bin/env bash
# R1: the held-out off-axis Li⁺ points (L5, job R1-Li3) and the B0 checks on the EC, DMC and EMC minima
# (README). One queue command job per call; it runs in the checkout that holds this file, from any directory.
#
#     bash studies/2026-12-22_r1-l5-and-checks/run.sh offaxis EC|DMC|EMC|VC
#     bash studies/2026-12-22_r1-l5-and-checks/run.sh checks EC|DMC|EMC
#
# Each job resumes from its JSON (a point or check that is saved is not computed again). Exit 0 only if the
# result file holds everything the job is for; otherwise non-zero. No time limit.
# OUT overrides the output folder (smoke tests); extra arguments go to the Python script (smoke tests only).
set -euo pipefail
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
root="$(cd "$here/../.." && pwd)"
cd "$root"
S=studies/2026-12-22_r1-l5-and-checks
out=${OUT:-$S/out}
mkdir -p "$out/psi4"
kind=${1:?offaxis or checks} sp=${2:?species}
shift 2
echo "start $kind $sp $(date -Is)"
case $kind in
offaxis)
    case $sp in
    EC | DMC | EMC) mp2=tools/qm/results/li_binding_mp2_aug-cc-pvtz.json ;;
    VC) mp2=tools/qm/results/r1_li_minima_mp2_aug-cc-pvtz.json ;;
    *) echo "no MP2/aTZ minimum for $sp" >&2; exit 2 ;;
    esac
    res=$out/r1_li_offaxis_$sp.json
    # design §3.5 L5: Li⁺ turned 30° about the carbonyl O at r0, in plane (both sides) and out of plane;
    # mp2cbs-cv only (the δ comes from the radial curve on the host), as in li_scan.py's own usage line
    bash tools/qm/run_psi4_capped.sh 12 4 tools/qm/li_scan.py --mp2-json "$mp2" --system "$sp" \
        --orientations inplane+ inplane- outofplane --offsets 0 --delta-at \
        --out "$res" --log-dir "$out/psi4" "$@"
    python3 - "$res" <<'PY'
import json, math, sys
pts = json.load(open(sys.argv[1]))["points"]
keys = sorted(p["key"] for p in pts if math.isfinite(p["levels"].get("mp2cbs-cv", {}).get("mp2cbs_kcalmol", math.nan)))
want = ["inplane++0.00", "inplane-+0.00", "outofplane+0.00"]  # li_scan keys: orientation + offset
print("points with a finite mp2cbs-cv:", keys)
sys.exit(0 if keys == want else 1)
PY
    ;;
checks)
    case $sp in EC | DMC | EMC) ;; *) echo "checks only for EC, DMC, EMC" >&2; exit 2 ;; esac
    res=$out/r1_checks_$sp.json
    # a copy of the committed minima result: geometry, descriptors and ESP are kept, only `checks` is added
    [ -s "$res" ] || cp "tools/qm/results/r1_minima_$sp.json" "$res"
    UCMD_PSI4_IMAGE=ucmd-psi4:1.9.1-d3 bash tools/qm/run_psi4_capped.sh 12 4 tools/qm/pol_r1_monomer.py \
        minima --species "$sp" --checks --out "$res" --log-dir "$out/psi4" "$@"
    python3 - "$res" "tools/qm/results/r1_minima_$sp.json" <<'PY'
import json, sys
new, old = (json.load(open(p)) for p in sys.argv[1:])
chk = new.get("checks", {})
missing = [k for k in ("field_0.002", "b3lyp5_ff_vs_cpks", "esp_b3lyp_vwn_rpa") if k not in chk]
same = all(new["conformers"][n]["opt"] == old["conformers"][n]["opt"] for n in old["conformers"])
print("checks missing:", missing, "| geometries as committed:", same)
sys.exit(0 if not missing and same else 1)
PY
    ;;
*)
    echo "unknown job $kind" >&2
    exit 2
    ;;
esac
echo "done $kind $sp $(date -Is)"
