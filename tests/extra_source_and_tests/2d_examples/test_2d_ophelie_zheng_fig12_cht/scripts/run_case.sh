#!/usr/bin/env bash
# Formal Zheng Fig.12 Z2 n48 case — build/run. Outputs go under the build tree, not docs/.
set -euo pipefail
CASE_DIR="$(cd "$(dirname "$0")/.." && pwd)"
ROOT="$(cd "$CASE_DIR/../../../.." && pwd)"
BUILD="${BUILD_DIR:-$ROOT/build_cpu_fsi2}"
CASE=test_2d_ophelie_zheng_fig12_cht
BIN="$BUILD/tests/extra_source_and_tests/2d_examples/$CASE/bin/$CASE"
OUT="${OUTPUT_DIR:-$BUILD/tests/extra_source_and_tests/2d_examples/$CASE/bin/output_z2_n48}"

cmd="${1:-help}"
case "$cmd" in
  cmake)
    cmake -S "$ROOT" -B "$BUILD"
    ;;
  build)
    cmake --build "$BUILD" -j"$(nproc)" --target "$CASE"
    ;;
  run|z2-n48)
    if [[ ! -x "$BIN" ]]; then
      echo "missing binary: $BIN (run: $0 build)" >&2
      exit 1
    fi
    mkdir -p "$OUT"
    cd "$OUT"
    stdbuf -oL -eL "$BIN" \
      --layers two --mode coupled --n 48 --end-time 80.1 \
      --profile-csv profiles.csv \
      --resolved-config resolved_config.json \
      --out solver_report.json | tee solver.log
    echo "outputs: $OUT"
    echo "reference (for offline compare): $CASE_DIR/reference/"
    ;;
  *)
    echo "Usage: $0 {cmake|build|run}"
    echo "  BUILD_DIR=$BUILD"
    echo "  OUTPUT_DIR=$OUT"
    echo "  CASE_DIR=$CASE_DIR"
    ;;
esac
