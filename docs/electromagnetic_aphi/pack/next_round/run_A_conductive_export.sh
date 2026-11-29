#!/usr/bin/env bash
# Post-freeze A1 conductive: frozen R0 solve + plate J export (for later A-T1).
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"
PACK="$ROOT/docs/electromagnetic_aphi/pack"
NR="$PACK/next_round"
DIAG="$PACK/diagnostics"
PG="$ROOT/build/tests/extra_source_and_tests/3d_examples/particle_generation_em/bin"
P3="$ROOT/build/tests/extra_source_and_tests/3d_examples/test_3d_aphi_ck_team7_native_geometry_bz_reference_probe/bin"
CASE_SNAP=multires_legacy_dp3_l2_fb08
CASE_ID=multires_legacy_dp3_l2
REP="$NR/reports/A_source_curl"
mkdir -p "$NR/logs" "$REP"

if [[ -f /opt/intel/oneapi/setvars.sh ]]; then
  # shellcheck disable=SC1091
  source /opt/intel/oneapi/setvars.sh >/dev/null 2>&1 || true
fi
export ONEAPI_DEVICE_SELECTOR="${ONEAPI_DEVICE_SELECTOR:-cuda:gpu}"

if [[ ! -f "$PG/reload_cases/${CASE_SNAP}/Air_rld.xml" ]]; then
  echo "ERROR: missing fb08 snapshot" >&2
  exit 1
fi

cd "$ROOT/build"
cmake --build . --target test_3d_aphi_ck_team7_native_geometry_bz_reference_probe -j
cp -a "$PG/reload_cases/${CASE_SNAP}/." "$PG/reload_cases/${CASE_ID}/"
cp -a "$PG/reload_cases" "$P3/"
cd "$P3"

export TEAM7_PLATE_JN=1
export TEAM7_EXPORT_PLATE_J=1
export TEAM7_EXPORT_PLATE_J_CSV="$REP/plate_current_particles.csv"
export TEAM7_GMRES_TOL=5e-3
export TEAM7_GMRES_MAX_OUTER=200
export TEAM7_DIAGNOSTIC_MAX_TRUE_REL=0.01
set +e
./test_3d_aphi_ck_team7_native_geometry_bz_reference_probe \
  --team7-dp=0.003 --team7-air=legacy --team7-reload-case="${CASE_ID}" \
  2>&1 | tee "$NR/logs/p3_A_conductive_export.log"
set -e
unset TEAM7_PLATE_JN TEAM7_EXPORT_PLATE_J TEAM7_EXPORT_PLATE_J_CSV \
  TEAM7_GMRES_TOL TEAM7_GMRES_MAX_OUTER TEAM7_DIAGNOSTIC_MAX_TRUE_REL

rm -rf "$REP/conductive"
cp -a team7_native_bz_reference_report "$REP/conductive"
python3 "$NR/scripts/report_four_l2.py" \
  --a1-probe "$REP/conductive/probe_A1_B1_Bz.csv" \
  --a2-probe "$REP/conductive/probe_A2_B2_Bz.csv" \
  --a1-ref "$DIAG/TEAM7_Bz_A1_B1_reference_mT.csv" \
  --a2-ref "$DIAG/TEAM7_Bz_A2_B2_reference_mT.csv" \
  --label A_conductive_R0 \
  --out "$REP/conductive/four_l2.txt"

echo "===== A conductive export done ====="
cat "$REP/conductive/four_l2.txt"
ls -l "$REP/plate_current_particles.csv" 2>/dev/null || echo "WARN: plate J csv missing"
