#!/usr/bin/env bash
# Run a Python script of tools/abinitio in the HIP OpenMM image on the GPU, as a queue command job
# (commands run in the repository root; paths in the arguments are relative to it):
#   python3 tools/queue/ucmd_queue.py submit command --needs gpu-hip-mixed -- \
#       bash tools/abinitio/run_gpu.sh tools/abinitio/s0_cost.py PACKAGE --out OUT.json
# Devices as in ucmd-engine/bridge/docker/ucmd-openmm-docker.sh (UCMD_OPENMM_DEVICES), image
# UCMD_OPENMM_IMAGE (default ucmd-openmm:gfx906-hip). The container is removed when this ends.
set -euo pipefail
root="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
cd "$root"
IMAGE="${UCMD_OPENMM_IMAGE:-ucmd-openmm:gfx906-hip}"
args=(--rm -i --init --device /dev/kfd --group-add "$(stat -c %g /dev/kfd)")
for dev in ${UCMD_OPENMM_DEVICES:-/dev/dri/renderD129}; do
  args+=(--device "$dev" --group-add "$(stat -c %g "$dev")")
done
NAME="ucmd-abinitio-$$-$(date +%s)"
setsid bash -c "while kill -0 $$ 2>/dev/null; do sleep 5; done; docker rm -f $NAME" \
  < /dev/null > /dev/null 2>&1 &
exec docker run "${args[@]}" --name "$NAME" -v "$root:$root" -w "$root" \
  --user "$(id -u):$(id -g)" -e HOME=/tmp "$IMAGE" python "$@"
