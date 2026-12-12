#!/usr/bin/env bash
# Run a Python script in the Psi4 image (tools/qm/Dockerfile) with the repository mounted at /work.
# For queue jobs (commands run in the repository root):
#   python3 tools/queue/ucmd_queue.py submit command --needs cpu -- \
#       bash tools/qm/run_psi4.sh tools/qm/ai1_ladder.py s66 --out tools/qm/results/x.json
# Paths in the arguments are relative to the repository root.
set -euo pipefail
root="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
cd "$root"
exec docker run --rm -u "$(id -u):$(id -g)" -e HOME=/tmp -e USER=psi4 \
    -v "$root:/work" -w /work ucmd-psi4:1.9.1 python "$@"
