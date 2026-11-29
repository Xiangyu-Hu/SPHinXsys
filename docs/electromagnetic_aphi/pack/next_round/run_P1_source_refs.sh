#!/usr/bin/env bash
# P1: vacuum on fb08 + coil particle export + particle BS + finite-section BS (+ refine check).
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"
PACK="$ROOT/docs/electromagnetic_aphi/pack"
NR="$PACK/next_round"
DIAG="$PACK/diagnostics"
PG="$ROOT/build/tests/extra_source_and_tests/3d_examples/particle_generation_em/bin"
P2="$ROOT/build/tests/extra_source_and_tests/3d_examples/test_3d_aphi_ck_team7_native_vacuum_source_b_sanity/bin"
CASE_SNAP=multires_legacy_dp3_l2_fb08
CASE_ID=multires_legacy_dp3_l2
REP="$NR/reports/P1_source"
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
cmake --build . --target test_3d_aphi_ck_team7_native_vacuum_source_b_sanity -j

cp -a "$PG/reload_cases/${CASE_SNAP}/." "$PG/reload_cases/${CASE_ID}/"
cp -a "$PG/reload_cases" "$P2/"
cd "$P2"

export TEAM7_EXPORT_COIL_SOURCE=1
export TEAM7_EXPORT_COIL_SOURCE_CSV="$REP/coil_source_particles.csv"
set +e
./test_3d_aphi_ck_team7_native_vacuum_source_b_sanity \
  --team7-dp=0.003 --team7-air=legacy --team7-reload-case="${CASE_ID}" \
  2>&1 | tee "$NR/logs/p2_P1_fb08_vacuum_export.log"
set -e
unset TEAM7_EXPORT_COIL_SOURCE TEAM7_EXPORT_COIL_SOURCE_CSV

rm -rf "$REP/vacuum"
cp -a team7_native_vacuum_source_b_sanity_report "$REP/vacuum"
# also copy audit if written under cwd
cp -a team7_native_source_rhs_audit "$REP/" 2>/dev/null || true

if [[ ! -f "$REP/coil_source_particles.csv" ]]; then
  # fallback path under cwd audit dir
  if [[ -f team7_native_source_rhs_audit/coil_source_particles.csv ]]; then
    cp -a team7_native_source_rhs_audit/coil_source_particles.csv "$REP/"
  else
    echo "ERROR: coil_source_particles.csv missing — rebuild with export helper?" >&2
    exit 1
  fi
fi

VAC_PROBE="$REP/vacuum/probe_A1_B1_Bz.csv"

python3 "$NR/scripts/biot_savart_from_coil_particles.py" \
  --coil-csv "$REP/coil_source_particles.csv" \
  --probe-csv "$VAC_PROBE" \
  --out-csv "$REP/A1_B1_vac_vs_particle_BS.csv" \
  | tee "$REP/particle_BS_summary.txt"

python3 "$NR/scripts/biot_savart_finite_section_racetrack.py" \
  --probe-csv "$VAC_PROBE" \
  --out-csv "$REP/A1_B1_vac_vs_finite_BS.csv" \
  --n-path 64 --n-radial 6 --n-axial 6 \
  --refine-check \
  | tee "$REP/finite_BS_summary.txt"

# historical filament
python3 "$DIAG/scripts/biot_savart_team7_racetrack.py" \
  --vacuum-probe "$VAC_PROBE" \
  --out-csv "$REP/A1_B1_vac_vs_filament_BS.csv" \
  | tee "$REP/filament_BS_summary.txt"

# reuse W7C total for decompose if R0 not run yet
TOT="${NR}/reports/R0_fb08/total/probe_A1_B1_Bz.csv"
if [[ ! -f "$TOT" ]]; then
  TOT="$DIAG/reports/W7_0deg/dp3_l2_fb08/probe_A1_B1_Bz.csv"
fi
python3 "$DIAG/scripts/compare_source_total_induced.py" \
  --vacuum-probe "$VAC_PROBE" \
  --total-probe "$TOT" \
  --reference "$DIAG/TEAM7_Bz_A1_B1_reference_mT.csv" \
  --out-csv "$REP/A1_B1_src_tot_ind.csv" \
  --sign-real 1 --sign-imag -1 \
  | tee "$REP/decompose_summary.txt"

echo "===== P1 done ====="
echo '--- particle BS ---'; cat "$REP/particle_BS_summary.txt"
echo '--- finite BS ---'; cat "$REP/finite_BS_summary.txt"
echo '--- filament BS ---'; cat "$REP/filament_BS_summary.txt"
