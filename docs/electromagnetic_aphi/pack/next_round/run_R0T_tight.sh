#!/usr/bin/env bash
# R0T: same fb08 reload, tighter GMRES tol (1e-3) — quantify solve tolerance on four L2.
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"
PACK="$ROOT/docs/electromagnetic_aphi/pack"
NR="$PACK/next_round"
DIAG="$PACK/diagnostics"
PG="$ROOT/build/tests/extra_source_and_tests/3d_examples/particle_generation_em/bin"
P3="$ROOT/build/tests/extra_source_and_tests/3d_examples/test_3d_aphi_ck_team7_native_geometry_bz_reference_probe/bin"
CASE_SNAP=multires_legacy_dp3_l2_fb08
CASE_ID=multires_legacy_dp3_l2
REP="$NR/reports/R0T_fb08_tight"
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
export TEAM7_GMRES_TOL=1e-3
export TEAM7_GMRES_MAX_OUTER=200
export TEAM7_DIAGNOSTIC_MAX_TRUE_REL=0.01
set +e
./test_3d_aphi_ck_team7_native_geometry_bz_reference_probe \
  --team7-dp=0.003 --team7-air=legacy --team7-reload-case="${CASE_ID}" \
  2>&1 | tee "$NR/logs/p3_R0T_fb08_tight.log"
set -e
unset TEAM7_PLATE_JN TEAM7_GMRES_TOL TEAM7_GMRES_MAX_OUTER TEAM7_DIAGNOSTIC_MAX_TRUE_REL

rm -rf "$REP/total"
cp -a team7_native_bz_reference_report "$REP/total"

python3 "$NR/scripts/report_four_l2.py" \
  --a1-probe "$REP/total/probe_A1_B1_Bz.csv" \
  --a2-probe "$REP/total/probe_A2_B2_Bz.csv" \
  --a1-ref "$DIAG/TEAM7_Bz_A1_B1_reference_mT.csv" \
  --a2-ref "$DIAG/TEAM7_Bz_A2_B2_reference_mT.csv" \
  --label R0T_tol1e-3 \
  --out "$REP/four_l2.txt"

BASE="$NR/reports/R0_fb08/total/probe_A1_B1_Bz.csv"
if [[ -f "$BASE" ]]; then
  python3 "$DIAG/scripts/compare_two_probe_profiles.py" \
    --a "$BASE" --b "$REP/total/probe_A1_B1_Bz.csv" \
    --reference "$DIAG/TEAM7_Bz_A1_B1_reference_mT.csv" \
    --label-a R0 --label-b R0T \
    --out-summary "$REP/R0_vs_R0T_A1.txt" || true
fi

echo "===== R0T done ====="
cat "$REP/four_l2.txt"
