#!/usr/bin/env bash
# R0: reproduce frozen fb08 total-field four L2 metrics (A1/A2 × 0°/90°).
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"
PACK="$ROOT/docs/electromagnetic_aphi/pack"
NR="$PACK/next_round"
DIAG="$PACK/diagnostics"
PG="$ROOT/build/tests/extra_source_and_tests/3d_examples/particle_generation_em/bin"
P3="$ROOT/build/tests/extra_source_and_tests/3d_examples/test_3d_aphi_ck_team7_native_geometry_bz_reference_probe/bin"
CASE_SNAP=multires_legacy_dp3_l2_fb08
CASE_ID=multires_legacy_dp3_l2
REP="$NR/reports/R0_fb08"
mkdir -p "$NR/logs" "$REP"

if [[ -f /opt/intel/oneapi/setvars.sh ]]; then
  # shellcheck disable=SC1091
  source /opt/intel/oneapi/setvars.sh >/dev/null 2>&1 || true
fi
export ONEAPI_DEVICE_SELECTOR="${ONEAPI_DEVICE_SELECTOR:-cuda:gpu}"

if [[ ! -f "$PG/reload_cases/${CASE_SNAP}/Air_rld.xml" ]]; then
  echo "ERROR: missing fb08 snapshot — run diagnostics/run_wave7_0deg_C_fb08.sh first" >&2
  exit 1
fi

cd "$ROOT/build"
cmake --build . --target test_3d_aphi_ck_team7_native_geometry_bz_reference_probe -j

# Stage fb08 into published id
cp -a "$PG/reload_cases/${CASE_SNAP}/." "$PG/reload_cases/${CASE_ID}/"
cp -a "$PG/reload_cases" "$P3/"

cd "$P3"
export TEAM7_PLATE_JN=1
export TEAM7_GMRES_TOL=5e-3
export TEAM7_GMRES_MAX_OUTER=200
export TEAM7_DIAGNOSTIC_MAX_TRUE_REL=0.01
set +e
./test_3d_aphi_ck_team7_native_geometry_bz_reference_probe \
  --team7-dp=0.003 --team7-air=legacy --team7-reload-case="${CASE_ID}" \
  2>&1 | tee "$NR/logs/p3_R0_fb08.log"
set -e
unset TEAM7_PLATE_JN TEAM7_GMRES_TOL TEAM7_GMRES_MAX_OUTER TEAM7_DIAGNOSTIC_MAX_TRUE_REL

rm -rf "$REP/total"
cp -a team7_native_bz_reference_report "$REP/total"
cp -a "$PG/reload_cases/${CASE_SNAP}/team7_native_geometry.txt" "$REP/" 2>/dev/null || true

python3 "$NR/scripts/report_four_l2.py" \
  --a1-probe "$REP/total/probe_A1_B1_Bz.csv" \
  --a2-probe "$REP/total/probe_A2_B2_Bz.csv" \
  --a1-ref "$DIAG/TEAM7_Bz_A1_B1_reference_mT.csv" \
  --a2-ref "$DIAG/TEAM7_Bz_A2_B2_reference_mT.csv" \
  --label R0_fb08 \
  --out "$REP/four_l2.txt"

echo '--- vs frozen W7C ---'
python3 "$NR/scripts/report_four_l2.py" \
  --a1-probe "$DIAG/reports/W7_0deg/dp3_l2_fb08/probe_A1_B1_Bz.csv" \
  --a2-probe "$DIAG/reports/W7_0deg/dp3_l2_fb08/probe_A2_B2_Bz.csv" \
  --a1-ref "$DIAG/TEAM7_Bz_A1_B1_reference_mT.csv" \
  --a2-ref "$DIAG/TEAM7_Bz_A2_B2_reference_mT.csv" \
  --label W7C_frozen_ref \
  --out "$REP/four_l2_frozen_ref.txt"

echo "===== R0 done ====="
cat "$REP/four_l2.txt"
