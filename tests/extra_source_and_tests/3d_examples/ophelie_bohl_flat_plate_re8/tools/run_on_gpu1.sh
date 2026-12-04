#!/usr/bin/env bash
# Force Bohl / Ophelie SPH jobs onto physical GPU1 (cuda:1).
# Usage: ./run_on_gpu1.sh [--] command [args...]
set -eo pipefail

if [[ "${1:-}" == "-h" || "${1:-}" == "--help" || $# -lt 1 ]]; then
  echo "Usage: $0 [--] command [args...]"
  echo "Sets ONEAPI_DEVICE_SELECTOR=cuda:1 (GPU0 left alone)."
  exit 2
fi

if [[ "$1" == "--" ]]; then
  shift
fi

# oneAPI setvars touches optional vars; do not enable nounset around it.
if [[ -f /opt/intel/oneapi/setvars.sh ]]; then
  # shellcheck disable=SC1091
  source /opt/intel/oneapi/setvars.sh --force >/dev/null
fi

export ONEAPI_DEVICE_SELECTOR=cuda:1
unset CUDA_VISIBLE_DEVICES || true

if [[ "${ONEAPI_DEVICE_SELECTOR}" != "cuda:1" ]]; then
  echo "ERROR: ONEAPI_DEVICE_SELECTOR must be cuda:1 (got '${ONEAPI_DEVICE_SELECTOR}')" >&2
  exit 1
fi

echo "[gpu1] ONEAPI_DEVICE_SELECTOR=${ONEAPI_DEVICE_SELECTOR}"
nvidia-smi -i 1 --query-gpu=index,name,memory.used,utilization.gpu --format=csv || true

exec "$@"
