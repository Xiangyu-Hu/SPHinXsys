#!/usr/bin/env bash
# Host-side NC smoke (needs real GPU + compiled solver). Run outside Cursor sandbox.
set -euo pipefail
LINUX_SRC="$(cd "$(dirname "$0")/.." && pwd)"
ROOT="$(cd "$LINUX_SRC/../../../.." && pwd)"   # .../docs/ophelie/software/linux_src → repo
SOLVER="$LINUX_SRC/bin/coldcrucible-solver"
CASE="$LINUX_SRC/examples/natural-convection/case.json"
BACKEND="${1:-nvidia_sycl_gpu}"   # or: sycl_cpu
STAGING="${OPHELIE_SMOKE_DIR:-$LINUX_SRC/examples/natural-convection/_smoke}"

mkdir -p "$STAGING"
echo "== repo=$ROOT backend=$BACKEND OPHELIE_BUILD=${OPHELIE_BUILD:-<default>} =="
# shellcheck disable=SC1091
source /opt/intel/oneapi/setvars.sh --force
nvidia-smi || echo "WARN: nvidia-smi failed (continue; adapter will enforce backend)"
sycl-ls || true
"$SOLVER" info --json | tee "$STAGING/info.json"
"$SOLVER" validate --config "$CASE" | tee "$STAGING/validate.json"
"$SOLVER" prepare --config "$CASE" --output "$STAGING/prepared" --backend "$BACKEND"
"$SOLVER" run --config "$CASE" --prepared "$STAGING/prepared" --output "$STAGING/run" --backend "$BACKEND"
"$SOLVER" inspect-run --run-dir "$STAGING/run" | tee "$STAGING/inspect.json"
echo "OK: see $STAGING/run/{summary.json,result-index.json,effective-case.json}"
