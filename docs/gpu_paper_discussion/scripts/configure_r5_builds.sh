#!/usr/bin/env bash
# Configure (cmake only) R5 identity build trees. Does NOT ninja by default.
# Usage:
#   configure_r5_builds.sh gpu-paper-cpu|gpu-paper-gpu|einsimo-cpu|einsimo-gpu|all [--build]
set -euo pipefail

ROOT=${GPU_PAPER_ROOT:-/home/yongchuan/SPHinXsys-gpu-paper}
EINSIMO=${EINSIMO_ROOT:-/home/yongchuan/SPHinXsys-EinSIMO-gearbox-paper}
VCPKG=${VCPKG_CMAKE:-$ROOT/../vcpkg/scripts/buildsystems/vcpkg.cmake}
TARGET=${1:?target}
DO_BUILD=0
[[ "${2:-}" == "--build" ]] && DO_BUILD=1

# shellcheck disable=SC1091
source /opt/intel/oneapi/setvars.sh --force >/dev/null 2>&1 || true
set -euo pipefail

cmake_gpu_paper_cpu() {
  local B=$ROOT/build_cpu_fp32_r5
  # Prefer real directory; if symlink to old tree with correct cache, keep it.
  if [[ -L "$B" ]]; then
    echo "NOTE: $B is symlink -> $(readlink "$B")"
  fi
  mkdir -p "$B"
  cmake -S "$ROOT" -B "$B" -G Ninja \
    -DCMAKE_BUILD_TYPE=Release \
    -DCMAKE_CXX_COMPILER=icpx \
    -DCMAKE_TOOLCHAIN_FILE="$VCPKG" \
    -DSPHINXSYS_USE_SYCL=OFF \
    -DSPHINXSYS_USE_FLOAT=ON \
    -DSPHINXSYS_BUILD_EXTRA_SOURCE_AND_TESTS=ON \
    -DSPHINXSYS_BUILD_2D_EXAMPLES=ON \
    -DSPHINXSYS_BUILD_3D_EXAMPLES=ON
  "$ROOT/docs/gpu_paper_discussion/scripts/assert_build_identity.sh" "$B" cpu fp32
}

cmake_gpu_paper_gpu() {
  local B=$ROOT/build_gpu_fp32_r5
  if [[ -L "$B" ]]; then
    echo "NOTE: $B is symlink -> $(readlink "$B")"
  fi
  mkdir -p "$B"
  cmake -S "$ROOT" -B "$B" -G Ninja \
    -DCMAKE_BUILD_TYPE=Release \
    -DCMAKE_CXX_COMPILER=icpx \
    -DCMAKE_TOOLCHAIN_FILE="$VCPKG" \
    -DSPHINXSYS_USE_SYCL=ON \
    -DSPHINXSYS_SYCL_TARGETS=nvptx64-nvidia-cuda \
    -DSPHINXSYS_USE_FLOAT=ON \
    -DSPHINXSYS_BUILD_EXTRA_SOURCE_AND_TESTS=ON \
    -DSPHINXSYS_BUILD_2D_EXAMPLES=ON \
    -DSPHINXSYS_BUILD_3D_EXAMPLES=ON
  "$ROOT/docs/gpu_paper_discussion/scripts/assert_build_identity.sh" "$B" gpu fp32
}

cmake_einsimo_cpu() {
  local B=$EINSIMO/build_cpu_fp32_r5
  mkdir -p "$B"
  cmake -S "$EINSIMO" -B "$B" -G Ninja \
    -DCMAKE_BUILD_TYPE=Release \
    -DCMAKE_CXX_COMPILER=icpx \
    -DCMAKE_TOOLCHAIN_FILE="$VCPKG" \
    -DSPHINXSYS_USE_SYCL=OFF \
    -DSPHINXSYS_USE_FLOAT=ON \
    -DSPHINXSYS_EXTRA_SRC=ON \
    -DSPHINXSYS_BUILD_2D_EXAMPLES=OFF \
    -DSPHINXSYS_BUILD_3D_EXAMPLES=ON
  "$ROOT/docs/gpu_paper_discussion/scripts/assert_build_identity.sh" "$B" cpu fp32
}

cmake_einsimo_gpu() {
  local B=$EINSIMO/build_gpu_fp32_r5
  # Default: reuse existing SYCL build if present; otherwise configure fresh.
  if [[ ! -d "$B" && -d "$EINSIMO/build" ]]; then
    ln -sfn build "$B"
    echo "NOTE: linked $B -> $EINSIMO/build (verify SYCL=ON)"
  else
    mkdir -p "$B"
    cmake -S "$EINSIMO" -B "$B" -G Ninja \
      -DCMAKE_BUILD_TYPE=Release \
      -DCMAKE_CXX_COMPILER=icpx \
      -DCMAKE_TOOLCHAIN_FILE="$VCPKG" \
      -DSPHINXSYS_USE_SYCL=ON \
      -DSPHINXSYS_SYCL_TARGETS=nvptx64-nvidia-cuda \
      -DSPHINXSYS_USE_FLOAT=ON \
      -DSPHINXSYS_BUILD_EXTRA_SOURCE_AND_TESTS=ON \
      -DSPHINXSYS_BUILD_2D_EXAMPLES=OFF \
      -DSPHINXSYS_BUILD_3D_EXAMPLES=ON
  fi
  local real=$B
  [[ -L "$B" ]] && real=$EINSIMO/$(readlink "$B")
  "$ROOT/docs/gpu_paper_discussion/scripts/assert_build_identity.sh" "$real" gpu fp32
}

case "$TARGET" in
  gpu-paper-cpu) cmake_gpu_paper_cpu ;;
  gpu-paper-gpu) cmake_gpu_paper_gpu ;;
  einsimo-cpu) cmake_einsimo_cpu ;;
  einsimo-gpu) cmake_einsimo_gpu ;;
  all)
    cmake_gpu_paper_cpu
    cmake_gpu_paper_gpu
    cmake_einsimo_cpu
    cmake_einsimo_gpu
    ;;
  *)
    echo "bad target=$TARGET"
    exit 2
    ;;
esac

if [[ "$DO_BUILD" == "1" ]]; then
  echo "NOTE: --build requested but target-specific ninja targets must be chosen manually"
  echo "  e.g. ninja -C $ROOT/build_gpu_fp32_r5 test_2d_gpu_paper_a4_two_phase_dambreak"
fi
