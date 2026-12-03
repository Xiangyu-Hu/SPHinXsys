#!/usr/bin/env bash
# FROZEN production pass (EM-Biot isolated kit): TEAM7 fb08, four L2 ≤10%.
# Marker: 3d_examples/.../FROZEN_FB08_FOUR_L2_PASS.md
#
# Usage: bash run_frozen_fb08_four_l2_pass.sh
#   (do NOT `source` this file)
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT="$(cd "$HERE/../../.." && pwd)"
KIT="$HERE"
REF_TEST="$KIT/3d_examples/reference_data/team7"
P3_BIN_REL="tests/extra_source_and_tests/team7_aphi_ck/3d_examples/test_3d_aphi_ck_team7_native_geometry_bz_reference_probe/bin"
CASE_SNAP=multires_legacy_dp3_l2_fb08
CASE_ID=multires_legacy_dp3_l2
OUT_DIR="${FROZEN_PASS_OUT:-$KIT/3d_examples/test_3d_aphi_ck_team7_native_geometry_bz_reference_probe/frozen_pass_out}"
GATE="${TEAM7_FOUR_L2_GATE:-0.10}"
BUILD="${OPHELIE_BUILD:-$ROOT/build-team7-aphi}"
CONVERT_PY="$KIT/scripts/convert_sphinxsys_rld_to_em_biot_reload_xml.py"
mkdir -p "$OUT_DIR"

if [[ -f /opt/intel/oneapi/setvars.sh ]]; then
  # shellcheck disable=SC1091
  source /opt/intel/oneapi/setvars.sh --force >/dev/null 2>&1 || true
fi
# This machine: only use GPU 1
export ONEAPI_DEVICE_SELECTOR="${ONEAPI_DEVICE_SELECTOR:-cuda:1}"

A1_REF="$REF_TEST/TEAM7_Bz_A1_B1_reference_mT.csv"
A2_REF="$REF_TEST/TEAM7_Bz_A2_B2_reference_mT.csv"
REPORT_PY="$KIT/scripts/report_four_l2.py"
if [[ ! -f "$REPORT_PY" ]]; then
  echo "ERROR: missing $REPORT_PY" >&2
  exit 1
fi
if [[ ! -d "$KIT/frozen_assets/reload_cases/${CASE_SNAP}" ]]; then
  echo "ERROR: missing frozen reload $KIT/frozen_assets/reload_cases/${CASE_SNAP}" >&2
  echo "See $KIT/LOCAL_ONLY_LARGE_FILES.txt" >&2
  exit 1
fi

P3="$BUILD/$P3_BIN_REL"
EXE="$P3/test_3d_aphi_ck_team7_native_geometry_bz_reference_probe"

# Skip reconfigure/rebuild when binary already exists (set TEAM7_FORCE_BUILD=1 to rebuild)
if [[ "${TEAM7_FORCE_BUILD:-0}" == "1" || ! -x "$EXE" ]]; then
  echo "Configuring/building into $BUILD ..."
  cmake -S "$ROOT" -B "$BUILD" -G Ninja \
    -DCMAKE_BUILD_TYPE=Release \
    -DCMAKE_C_COMPILER=icx \
    -DCMAKE_CXX_COMPILER=icpx \
    -DCMAKE_TOOLCHAIN_FILE="${CMAKE_TOOLCHAIN_FILE:-/home/yongchuan/vcpkg/scripts/buildsystems/vcpkg.cmake}" \
    -DSPHINXSYS_USE_SYCL=ON \
    -DSPHINXSYS_SYCL_TARGETS=nvptx64-nvidia-cuda \
    -DSPHINXSYS_3D=ON \
    -DSPHINXSYS_2D=OFF \
    -DSPHINXSYS_BUILD_TESTS=ON \
    -DSPHINXSYS_BUILD_3D_EXAMPLES=ON \
    -DSPHINXSYS_BUILD_EXTRA_SOURCE_AND_TESTS=ON \
    -DSPHINXSYS_BUILD_2D_EXAMPLES=OFF \
    -DSPHINXSYS_BUILD_OPTIMIZATION_EXAMPLES=OFF \
    -DSPHINXSYS_BUILD_UNIT_TESTS=OFF \
    -DSPHINXSYS_BUILD_MODULES=OFF \
    -DSPHINXSYS_BUILD_PYTHON_INTERFACE=OFF \
    -DSPHINXSYS_BUILD_TEAM7_APHI_CK=ON

  BUILD_JOBS="${TEAM7_BUILD_JOBS:-8}"
  cmake --build "$BUILD" --target \
    particle_generation_em_team7_aphi \
    test_3d_aphi_ck_team7_native_geometry_bz_reference_probe -j"${BUILD_JOBS}" \
    2>&1 | tee "${TEAM7_BUILD_LOG:-$OUT_DIR/build.log}"
else
  echo "Using existing binary: $EXE"
fi

if [[ ! -x "$EXE" ]]; then
  echo "ERROR: missing executable $EXE" >&2
  exit 1
fi

# Stage sphinxsys snapshot into reload_cases/, then convert to EM-Biot Reload.xml
mkdir -p "$P3/reload_cases/${CASE_ID}" "$P3/reload"
cp -a "$KIT/frozen_assets/reload_cases/${CASE_SNAP}/." "$P3/reload_cases/${CASE_ID}/"
cp -a "$KIT/frozen_assets/reload_cases/${CASE_SNAP}/." "$P3/reload/"

if [[ ! -f "$P3/reload/Reload.xml" ]]; then
  echo "Converting sphinxsys *_rld.xml -> EM-Biot Reload.xml ..."
  python3 "$CONVERT_PY" "$P3/reload" -o "$P3/reload/Reload.xml"
  # Keep a converted copy next to the case for faster restage
  cp -a "$P3/reload/Reload.xml" "$P3/reload_cases/${CASE_ID}/Reload.xml"
fi

# Production defaults only — strip diagnostic levers.
unset TEAM7_PROBE_SAMPLE TEAM7_PROBE_RESAMPLE || true
unset TEAM7_PHI_FREE_INSULATION TEAM7_SHELL_A_TAU_BC || true
unset TEAM7_PLATE_SIGMA TEAM7_PLATE_SIGMA_SCALE || true
unset TEAM7_PLATE_TOPFACE_SIGMA_SCALE TEAM7_PLATE_BULK_SIGMA_SCALE || true
unset TEAM7_TOPFACE_REACTION_PHASE_DEG TEAM7_PLATE_TOPFACE_SHELL_M || true
unset TEAM7_GRAD_PHI_COUPLING TEAM7_DIV_SIGMA_A_COUPLING || true
unset TEAM7_PLATE_H_MATCH_AIR || true
export TEAM7_GMRES_TOL=5e-3
export TEAM7_GMRES_MAX_OUTER=200
export TEAM7_DIAGNOSTIC_MAX_TRUE_REL=0.01

{
  echo "FROZEN_FB08_FOUR_L2_PASS"
  echo "gate=${GATE}"
  echo "case_snap=${CASE_SNAP} alias=${CASE_ID}"
  echo "build=${BUILD}"
  echo "ONEAPI_DEVICE_SELECTOR=${ONEAPI_DEVICE_SELECTOR}"
  env | grep -E '^TEAM7_' | sort || true
} | tee "$OUT_DIR/env_snapshot.txt"

cd "$P3"
echo "Running frozen solve in $P3 ..."
set +e
./test_3d_aphi_ck_team7_native_geometry_bz_reference_probe \
  --team7-dp=0.003 --team7-air=legacy --team7-reload-case="${CASE_ID}" \
  2>&1 | tee "$OUT_DIR/solve.log"
rc=${PIPESTATUS[0]}
set -e

rm -rf "$OUT_DIR/total"
cp -a team7_native_bz_reference_report "$OUT_DIR/total"

python3 "$REPORT_PY" \
  --a1-probe "$OUT_DIR/total/probe_A1_B1_Bz.csv" \
  --a2-probe "$OUT_DIR/total/probe_A2_B2_Bz.csv" \
  --a1-ref "$A1_REF" \
  --a2-ref "$A2_REF" \
  --label "FROZEN_fb08_four_l2_pass" \
  --out "$OUT_DIR/four_l2.txt" \
  --gate "$GATE"
gate_rc=$?

if ! grep -q 'team7_probe_sample_mode=kernel' "$OUT_DIR/solve.log"; then
  echo "ERROR: expected team7_probe_sample_mode=kernel" >&2
  exit 1
fi

{
  echo "===== FROZEN fb08 four-L2 pass ====="
  cat "$OUT_DIR/four_l2.txt"
  echo "solver_rc=${rc} gate_rc=${gate_rc} gate=${GATE}"
  grep 'team7_probe_sample_mode=' "$OUT_DIR/solve.log" | head -3
} | tee "$OUT_DIR/COMPARE.txt"

if [[ "$rc" -ne 0 || "$gate_rc" -ne 0 ]]; then
  echo "FAIL: frozen pass did not clear four-L2≤${GATE}" >&2
  exit 1
fi
echo "===== PASS: $OUT_DIR ====="
