#!/usr/bin/env bash
# Run a Python script in the Psi4 image (tools/qm/Dockerfile) with the repository mounted at /work.
# For queue jobs (commands run in the repository root):
#   python3 tools/queue/ucmd_queue.py submit command --needs cpu -- \
#       bash tools/qm/run_psi4.sh tools/qm/ai1_ladder.py s66 --out tools/qm/results/x.json
# Paths in the arguments are relative to the repository root.
# UCMD_PSI4_IMAGE selects another image (POL-R1: ucmd-psi4:1.9.1-d3, tools/qm/Dockerfile.d3).
# UCMD_PSI4_MOUNTS: extra folders (separated by spaces) that the container sees under their own path, for an --out
# outside the checkout, e.g. on ~/ucmd-runs.
# The image, its ID and the git state of the checkout are passed in for the results' provenance.
set -euo pipefail
root="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
cd "$root"
image="${UCMD_PSI4_IMAGE:-ucmd-psi4:1.9.1}"
image_id="$(docker image inspect -f '{{.Id}}' "$image" 2>/dev/null || true)"
head="$(git rev-parse HEAD 2>/dev/null || true)"
dirty="$(git status --porcelain --untracked-files=no -- tools/qm 2>/dev/null | wc -l)"
mounts=()
for dir in ${UCMD_PSI4_MOUNTS:-}; do
    mounts+=(-v "$dir:$dir")
done
# The label lets the queue worker find this container and `docker pause` it when the queue is
# paused (UCMD_QUEUE_JOB is set by the worker; tools/queue/qworker.py, Worker.freezes).
exec docker run --rm -u "$(id -u):$(id -g)" -e HOME=/tmp -e USER=psi4 \
    --label "ucmd.queue.job=${UCMD_QUEUE_JOB:-none}" \
    -e UCMD_PSI4_IMAGE="$image" -e UCMD_PSI4_IMAGE_ID="$image_id" \
    -e UCMD_GIT_HEAD="$head" -e UCMD_GIT_DIRTY="$dirty" \
    "${mounts[@]}" -v "$root:/work" -w /work "$image" python "$@"
