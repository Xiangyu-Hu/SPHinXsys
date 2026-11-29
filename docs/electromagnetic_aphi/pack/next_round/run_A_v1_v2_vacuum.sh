#!/usr/bin/env bash
# Post-freeze A: R0 optional skip; vacuum P1 + A-V1 (direct BS) + A-V2 (BS A → original curl).
# Uses frozen fb08 reload. Does not regenerate particles.
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"
PACK="$ROOT/docs/electromagnetic_aphi/pack"
NR="$PACK/next_round"
PG="$ROOT/build/tests/extra_source_and_tests/3d_examples/particle_generation_em/bin"
P2="$ROOT/build/tests/extra_source_and_tests/3d_examples/test_3d_aphi_ck_team7_native_vacuum_source_b_sanity/bin"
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
  echo "ERROR: missing fb08 snapshot at $PG/reload_cases/${CASE_SNAP}" >&2
  exit 1
fi

cd "$ROOT/build"
cmake --build . --target \
  test_3d_aphi_ck_team7_native_vacuum_source_b_sanity \
  test_3d_aphi_ck_team7_native_geometry_bz_reference_probe \
  -j

cp -a "$PG/reload_cases/${CASE_SNAP}/." "$PG/reload_cases/${CASE_ID}/"
cp -a "$PG/reload_cases" "$P2/"
cp -a "$PG/reload_cases" "$P3/"

# --- vacuum + coil export + A-V2 curl replay ---
cd "$P2"
export TEAM7_EXPORT_COIL_SOURCE=1
export TEAM7_EXPORT_COIL_SOURCE_CSV="$REP/coil_source_particles.csv"
export TEAM7_AV2_CURL_REPLAY=1
set +e
./test_3d_aphi_ck_team7_native_vacuum_source_b_sanity \
  --team7-dp=0.003 --team7-air=legacy --team7-reload-case="${CASE_ID}" \
  2>&1 | tee "$NR/logs/p2_A_vacuum_av2.log"
set -e
unset TEAM7_EXPORT_COIL_SOURCE TEAM7_EXPORT_COIL_SOURCE_CSV TEAM7_AV2_CURL_REPLAY

rm -rf "$REP/vacuum"
cp -a team7_native_vacuum_source_b_sanity_report "$REP/vacuum"
if [[ ! -f "$REP/coil_source_particles.csv" && -f team7_native_source_rhs_audit/coil_source_particles.csv ]]; then
  cp -a team7_native_source_rhs_audit/coil_source_particles.csv "$REP/"
fi

python3 "$NR/scripts/compare_A_v1_v2.py" \
  --coil-csv "$REP/coil_source_particles.csv" \
  --a1-sph "$REP/vacuum/probe_A1_B1_Bz.csv" \
  --a2-sph "$REP/vacuum/probe_A2_B2_Bz.csv" \
  --out-dir "$REP" \
  --label A-V1 \
  | tee "$REP/A-V1_summary.txt"

if [[ -f "$REP/vacuum/probe_A1_B1_Bz_av2.csv" ]]; then
  python3 "$NR/scripts/compare_A_v1_v2.py" \
    --coil-csv "$REP/coil_source_particles.csv" \
    --a1-sph "$REP/vacuum/probe_A1_B1_Bz_av2.csv" \
    --a2-sph "$REP/vacuum/probe_A2_B2_Bz_av2.csv" \
    --out-dir "$REP" \
    --label A-V2 \
    | tee "$REP/A-V2_summary.txt"
else
  echo "WARN: missing AV2 probe csv — check TEAM7_AV2_CURL_REPLAY rebuild" >&2
fi

{
  echo "===== A-V1 / A-V2 vacuum ====="
  echo "--- A-V1 (SPH vacuum B vs particle BS) ---"
  cat "$REP/A-V1_summary.txt" 2>/dev/null || true
  echo "--- A-V2 (curl(A_BS) vs particle BS) ---"
  cat "$REP/A-V2_summary.txt" 2>/dev/null || true
  echo "--- av2 meta ---"
  cat "$REP/vacuum/av2_curl_replay_meta.csv" 2>/dev/null || true
} | tee "$REP/COMPARE.txt"

echo "===== A vacuum done ====="
echo "next (conductive export, same GPU session or separate):"
echo "  bash $NR/run_A_conductive_export.sh"
