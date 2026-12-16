#!/usr/bin/env bash
# Assert CMakeCache identity for a build root vs expected backend.
# Usage: assert_build_identity.sh <build_root> <cpu|gpu> [fp32|fp64]
set -euo pipefail
BUILD=${1:?build_root}
EXPECT=${2:?cpu|gpu}
PREC=${3:-}

CACHE="$BUILD/CMakeCache.txt"
if [[ ! -f "$CACHE" ]]; then
  echo "FATAL: missing $CACHE"
  exit 70
fi

sycl=$(rg -n '^SPHINXSYS_USE_SYCL:BOOL=' "$CACHE" | head -1 | cut -d= -f2)
float=$(rg -n '^SPHINXSYS_USE_FLOAT:BOOL=' "$CACHE" | head -1 | cut -d= -f2 || true)
echo "[identity] build=$BUILD USE_SYCL=$sycl USE_FLOAT=${float:-?} expect=$EXPECT prec=${PREC:-any}"

case "$EXPECT" in
  cpu|host)
    if [[ "$sycl" != "OFF" ]]; then
      echo "FATAL: expected host/CPU build (SYCL=OFF) but SPHINXSYS_USE_SYCL=$sycl in $CACHE"
      exit 71
    fi
    ;;
  gpu|cuda|sycl_gpu)
    if [[ "$sycl" != "ON" ]]; then
      echo "FATAL: expected GPU/SYCL build (SYCL=ON) but SPHINXSYS_USE_SYCL=$sycl in $CACHE"
      exit 72
    fi
    ;;
  *)
    echo "FATAL: unknown expect=$EXPECT"
    exit 75
    ;;
esac

if [[ "$PREC" == "fp32" ]]; then
  # Accept ON/TRUE/1 — GPU tree may still have USE_FLOAT=OFF with sizeof(Real)=4 historically.
  if [[ "$float" == "OFF" || "$float" == "FALSE" || "$float" == "0" ]]; then
    echo "WARN: USE_FLOAT=$float while prec=fp32 requested — verify sizeof(Real) at runtime"
  fi
fi
exit 0
