#!/usr/bin/env bash
# R3b: plate=1.5 mm with plate h matched to air fine-band (fixes source-sided contact collapse).
# Reuses existing reload_cases/multires_legacy_dp3_l2_plate1p5 (no regenerations required).
# Compares: fb08 baseline | plate1p5 h_match=ON | plate1p5 h_match=OFF (control).
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"
PACK="$ROOT/docs/electromagnetic_aphi/pack"
NR="$PACK/next_round"
DIAG="$PACK/diagnostics"
PG="$ROOT/build/tests/extra_source_and_tests/3d_examples/particle_generation_em/bin"
P3="$ROOT/build/tests/extra_source_and_tests/3d_examples/test_3d_aphi_ck_team7_native_geometry_bz_reference_probe/bin"
REP="$NR/reports/R3b_plate_h_match"
BASE_SNAP=multires_legacy_dp3_l2_fb08
BASE_ID=multires_legacy_dp3_l2
PLATE_ID=multires_legacy_dp3_l2_plate1p5
mkdir -p "$NR/logs" "$REP"

if [[ -f /opt/intel/oneapi/setvars.sh ]]; then
  # shellcheck disable=SC1091
  source /opt/intel/oneapi/setvars.sh >/dev/null 2>&1 || true
fi
export ONEAPI_DEVICE_SELECTOR="${ONEAPI_DEVICE_SELECTOR:-cuda:gpu}"

cd "$ROOT/build"
cmake --build . --target test_3d_aphi_ck_team7_native_geometry_bz_reference_probe -j

if [[ ! -f "$PG/reload_cases/${PLATE_ID}/Air_rld.xml" ]]; then
  echo "error: missing $PG/reload_cases/${PLATE_ID}; run run_R3_plate_refine_1p5.sh first" >&2
  exit 1
fi
if [[ -f "$PG/reload_cases/${BASE_SNAP}/Air_rld.xml" ]]; then
  mkdir -p "$PG/reload_cases/${BASE_ID}"
  cp -a "$PG/reload_cases/${BASE_SNAP}/." "$PG/reload_cases/${BASE_ID}/"
fi
cp -a "$PG/reload_cases" "$P3/"

run_probe() {
  local tag="$1"
  local case_id="$2"
  local dp_plate_arg="${3:-}"
  local h_match="${4:-}" # empty | 0 | 1
  local out="$REP/${tag}"
  mkdir -p "$out"
  cd "$P3"
  if [[ -d "$PG/reload_cases/${case_id}" ]]; then
    mkdir -p "$P3/reload_cases/${case_id}"
    cp -a "$PG/reload_cases/${case_id}/." "$P3/reload_cases/${case_id}/"
  fi

  export TEAM7_PLATE_JN=1
  export TEAM7_SOLVE_AUDIT=1
  export TEAM7_CONTACT_CENSUS=1
  export TEAM7_GMRES_TOL=5e-3
  export TEAM7_GMRES_MAX_OUTER=200
  export TEAM7_DIAGNOSTIC_MAX_TRUE_REL=0.01
  if [[ -n "$h_match" ]]; then
    export TEAM7_PLATE_H_MATCH_AIR="$h_match"
  else
    unset TEAM7_PLATE_H_MATCH_AIR || true
  fi

  set +e
  # shellcheck disable=SC2086
  ./test_3d_aphi_ck_team7_native_geometry_bz_reference_probe \
    --team7-dp=0.003 --team7-air=legacy --team7-reload-case="${case_id}" \
    ${dp_plate_arg} \
    2>&1 | tee "$NR/logs/p3_R3b_${tag}.log"
  set -e
  unset TEAM7_PLATE_JN TEAM7_SOLVE_AUDIT TEAM7_CONTACT_CENSUS \
    TEAM7_GMRES_TOL TEAM7_GMRES_MAX_OUTER TEAM7_DIAGNOSTIC_MAX_TRUE_REL TEAM7_PLATE_H_MATCH_AIR

  rm -rf "$out/total"
  cp -a team7_native_bz_reference_report "$out/total"
  python3 "$NR/scripts/report_four_l2.py" \
    --a1-probe "$out/total/probe_A1_B1_Bz.csv" \
    --a2-probe "$out/total/probe_A2_B2_Bz.csv" \
    --a1-ref "$DIAG/TEAM7_Bz_A1_B1_reference_mT.csv" \
    --a2-ref "$DIAG/TEAM7_Bz_A2_B2_reference_mT.csv" \
    --label "R3b_${tag}" \
    --out "$out/four_l2.txt"
}

# 1) fb08 baseline (no independent plate)
run_probe "plate3mm_fb08" "${BASE_ID}" "" ""

# 2) plate1p5 with h-match ON (default path under test)
run_probe "plate1p5_hmatch_on" "${PLATE_ID}" "--team7-dp-plate=0.0015" "1"

# 3) plate1p5 control: h-match OFF (reproduce R3 failure)
run_probe "plate1p5_hmatch_off" "${PLATE_ID}" "--team7-dp-plate=0.0015" "0"

{
  echo "===== R3b plate h-match compare ====="
  for tag in plate3mm_fb08 plate1p5_hmatch_on plate1p5_hmatch_off; do
    echo
    echo "--- $tag ---"
    cat "$REP/${tag}/four_l2.txt" 2>/dev/null || echo "(missing four_l2)"
    echo "summary:"
    rg -n "final_true_rel|solver_ok|A1_B1_max_abs_Bz" "$REP/${tag}/total/summary.csv" 2>/dev/null || true
    echo "joule:"
    rg -n "plate_joule_integral" "$REP/${tag}/total/plate_jn_stats.csv" 2>/dev/null || true
    echo "census:"
    rg -n "sph_reference|dp_plate|plate_to_air_nb_mean_nz|air_to_plate_near_plate_nb_mean_nz|plate_particles" \
      "$REP/${tag}/total/contact_census.csv" 2>/dev/null || true
    echo "log h_match:"
    rg -n "plate_h_match_air|plate_h_spacing_ratio|plate_h_ref_m" "$NR/logs/p3_R3b_${tag}.log" 2>/dev/null | head -5 || true
  done
} | tee "$REP/COMPARE.txt"

echo "===== R3b done ====="
cat "$REP/COMPARE.txt"
