#!/usr/bin/env bash
# Li+(EC)4 from twisted rings (README.md): two CPU queue jobs, the second one after the first.
#
#     bash <checkout>/studies/2026-12-31_li-ec4-twisted/run.sh opt     # geometry, wB97X-D/def2-SVP, about 1 to 4 h
#     bash <checkout>/studies/2026-12-31_li-ec4-twisted/run.sh sp      # energies, wB97M-V/def2-TZVPD with CP, about 3.5 h
#
# Started in the UnitcellMD root (its analysis environment is used for the check). The Psi4 script and its settings are those
# of the other four clusters: tools/qm/cluster_dft.py, `--opt-coordinates both --geometry-only` for the geometry (T6 amendment
# 4), `--geometries` with counterpoise for the energies (amendment 5). A finished step is not repeated.
# `opt` ends with the check of README "Reading", items 1 to 3. If it fails, the job fails, and `sp` never starts.
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO="$(cd "$HERE/../.." && pwd)"
ROOT="${UCMD_WORKSPACE_ROOT:-$PWD}"
DATA="${UCMD_LI_EC4_DATA:-$HOME/ucmd-runs/2026-12-31_li-ec4}"
PY="$ROOT/ucmd-analysis/.venv/bin/python"
START=studies/2026-12-31_li-ec4-twisted/li_ec4_twisted.xyz   # as the container sees it, under /work
GEO="$DATA/cluster_wb97x-d.json"
SP="$DATA/cluster_wb97m-v_sp.json"

refuse() { echo "li-ec4: $1; not started" >&2; exit 2; }
# The script and the image that made the other clusters' single points (job a1fd). Its image ID was not recorded; this
# is the only ucmd-psi4:1.9.1 of this computer, built before the first cluster was optimized.
sha256sum --check --quiet - <<SUMS || refuse "cluster_dft.py differs from the one of the other clusters"
$(cat "$HERE/cluster_dft.sha256")  $REPO/tools/qm/cluster_dft.py
SUMS
image_id=$(docker image inspect -f '{{.Id}}' ucmd-psi4:1.9.1)
[ "$image_id" = sha256:67fc357bf30a426b635073a5653528ed5a21821417bc27242da5197f9fe2689e ] || refuse "another Psi4 image"
[ -x "$PY" ] || refuse "no analysis environment under $ROOT"
mkdir -p "$DATA"

# run_psi4_capped.sh appends --memory: at most 12 GB as in job a1fd, less if the computer has less free (time, not results)
psi() { UCMD_PSI4_MOUNTS="$DATA" bash "$REPO/tools/qm/run_psi4_capped.sh" 12 8 tools/qm/cluster_dft.py "$START" "$@" --threads 12; }

echo "li-ec4 ${1:-}: start $(date -Is), checkout $(git -C "$REPO" rev-parse --short HEAD), image $image_id"
case "${1:-}" in
  opt)
    psi --functional wb97x-d --opt-coordinates both --geometry-only --out "$GEO"
    "$PY" "$HERE/li_ec4.py" gate "$GEO"
    ;;
  sp)
    [ -f "$GEO" ] || refuse "no geometry $GEO"
    psi --functional wb97m-v --geometries "$GEO" --out "$SP"
    ;;
  *) echo "usage: run.sh opt|sp" >&2; exit 2 ;;
esac
echo "li-ec4 $1: done $(date -Is)"
