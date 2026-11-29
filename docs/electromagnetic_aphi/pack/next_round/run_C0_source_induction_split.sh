#!/usr/bin/env bash
# C0: algebraic source/induction split — vacuum A_src, then conductive A_ind vs monolith.
# Uses frozen fb08 reload. Three GMRES solves (vac + split + mono).
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"
PACK="$ROOT/docs/electromagnetic_aphi/pack"
NR="$PACK/next_round"
PG="$ROOT/build/tests/extra_source_and_tests/3d_examples/particle_generation_em/bin"
C0="$ROOT/build/tests/extra_source_and_tests/3d_examples/test_3d_aphi_ck_team7_native_source_induction_c0/bin"
CASE_SNAP=multires_legacy_dp3_l2_fb08
CASE_ID=multires_legacy_dp3_l2
REP="$NR/reports/C0_source_induction"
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
cmake "$ROOT" -DTEAM7_NATIVE_RELOAD_DIR="$PG/reload_cases/${CASE_SNAP}" >/tmp/cmake_c0_cfg.log 2>&1 || true
cmake --build . --target test_3d_aphi_ck_team7_native_source_induction_c0 -j

cp -a "$PG/reload_cases/${CASE_SNAP}/." "$PG/reload_cases/${CASE_ID}/"
cp -a "$PG/reload_cases" "$C0/"

cd "$C0"
export TEAM7_GMRES_TOL=5e-3
export TEAM7_GMRES_MAX_OUTER=200
export TEAM7_DIAGNOSTIC_MAX_TRUE_REL=0.01
set +e
./test_3d_aphi_ck_team7_native_source_induction_c0 \
  --team7-dp=0.003 --team7-air=legacy --team7-reload-case="${CASE_ID}" \
  2>&1 | tee "$NR/logs/c0_source_induction.log"
set -e
unset TEAM7_GMRES_TOL TEAM7_GMRES_MAX_OUTER TEAM7_DIAGNOSTIC_MAX_TRUE_REL

rm -rf "$REP/run"
mkdir -p "$REP/run"
if [[ -d team7_native_source_induction_c0_report ]]; then
  cp -a team7_native_source_induction_c0_report/. "$REP/run/"
fi

{
  echo "===== C0 source/induction split ====="
  echo "--- c0_summary.csv ---"
  cat "$REP/run/c0_summary.csv" 2>/dev/null || true
  echo "--- c0_split_vs_mono_l2.csv ---"
  cat "$REP/run/c0_split_vs_mono_l2.csv" 2>/dev/null || true
  echo "--- log tail ---"
  tail -n 40 "$NR/logs/c0_source_induction.log" 2>/dev/null || true
} | tee "$REP/COMPARE.txt"

echo "===== C0 done ====="
echo "report: $REP"
echo "log: $NR/logs/c0_source_induction.log"
