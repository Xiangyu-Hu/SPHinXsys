#!/usr/bin/env bash
# C1: open-space Biot–Savart coil A_src + conductive A_ind (near-field fill by default).
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"
PACK="$ROOT/docs/electromagnetic_aphi/pack"
NR="$PACK/next_round"
PG="$ROOT/build/tests/extra_source_and_tests/3d_examples/particle_generation_em/bin"
C0="$ROOT/build/tests/extra_source_and_tests/3d_examples/test_3d_aphi_ck_team7_native_source_induction_c0/bin"
CASE_SNAP=multires_legacy_dp3_l2_fb08
CASE_ID=multires_legacy_dp3_l2
REP="$NR/reports/C1_bs_source_induction"
mkdir -p "$NR/logs" "$REP"

if [[ -f /opt/intel/oneapi/setvars.sh ]]; then
  # shellcheck disable=SC1091
  source /opt/intel/oneapi/setvars.sh >/dev/null 2>&1 || true
fi
export ONEAPI_DEVICE_SELECTOR="${ONEAPI_DEVICE_SELECTOR:-cuda:gpu}"

if [[ ! -f "$PG/reload_cases/${CASE_SNAP}/Air_rld.xml" ]]; then
  echo "ERROR: missing fb08 snapshot at $PG/reload_cases/${CASE_SNAP}" >&2
  exit 1
fi

cd "$ROOT/build"
cmake --build . --target test_3d_aphi_ck_team7_native_source_induction_c0 -j

cp -a "$PG/reload_cases/${CASE_SNAP}/." "$PG/reload_cases/${CASE_ID}/"
cp -a "$PG/reload_cases" "$C0/"

cd "$C0"
export TEAM7_C1_BS_ASRC=1
export TEAM7_C1_BS_NEAR_ONLY=1
export TEAM7_C1_BS_MARGIN_M=0.12
export TEAM7_GMRES_TOL=5e-3
export TEAM7_GMRES_MAX_OUTER=200
export TEAM7_DIAGNOSTIC_MAX_TRUE_REL=0.01
set +e
./test_3d_aphi_ck_team7_native_source_induction_c0 \
  --team7-dp=0.003 --team7-air=legacy --team7-reload-case="${CASE_ID}" \
  2>&1 | tee "$NR/logs/c1_bs_source_induction.log"
set -e
unset TEAM7_C1_BS_ASRC TEAM7_C1_BS_NEAR_ONLY TEAM7_C1_BS_MARGIN_M
unset TEAM7_GMRES_TOL TEAM7_GMRES_MAX_OUTER TEAM7_DIAGNOSTIC_MAX_TRUE_REL

rm -rf "$REP/run"
mkdir -p "$REP/run"
if [[ -d team7_native_source_induction_c1_report ]]; then
  cp -a team7_native_source_induction_c1_report/. "$REP/run/"
fi

{
  echo "===== C1 BS A_src split ====="
  cat "$REP/run/c1_summary.csv" 2>/dev/null || true
  echo "--- log key ---"
  grep -E 'team7_c1_|final_passed' "$NR/logs/c1_bs_source_induction.log" || true
} | tee "$REP/COMPARE.txt"

echo "===== C1 done ====="
echo "report: $REP"
echo "baseline mono four_max ~10.4% (C0b); C1 four_max in c1_summary.csv"
