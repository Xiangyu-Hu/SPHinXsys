#!/usr/bin/env bash
# R3 diagnose: fb08 plate=3 mm vs plate=1.5 mm — contact census + SOLVE_AUDIT + plate_jn.
# Does NOT regenerate particles unless cases are missing.
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"
PACK="$ROOT/docs/electromagnetic_aphi/pack"
NR="$PACK/next_round"
DIAG="$PACK/diagnostics"
PG="$ROOT/build/tests/extra_source_and_tests/3d_examples/particle_generation_em/bin"
P3="$ROOT/build/tests/extra_source_and_tests/3d_examples/test_3d_aphi_ck_team7_native_geometry_bz_reference_probe/bin"
REP="$NR/reports/R3_plate1p5_diagnose"
LEGACY="$NR/reports/R3_plate_refine"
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
cmake --build . --target particle_generation_em test_3d_aphi_ck_team7_native_geometry_bz_reference_probe -j

ensure_plate1p5() {
  if [[ -f "$PG/reload_cases/${PLATE_ID}/Air_rld.xml" ]]; then
    echo "reuse reload_cases/${PLATE_ID}"
    return 0
  fi
  echo "generating missing ${PLATE_ID}..."
  cd "$PG"
  ./particle_generation_em \
    --team7-air=legacy --team7-dp=0.003 --team7-dp-plate=0.0015 \
    --team7-discretization=multires --team7-air-refinement-level=2 \
    --team7-air-fine-band-m=0.08 \
    --relax=1 --state_recording=false \
    2>&1 | tee "$NR/logs/gen_R3_plate1p5_diag.log"
}

ensure_fb08() {
  if [[ -f "$PG/reload_cases/${BASE_SNAP}/Air_rld.xml" ]]; then
    mkdir -p "$PG/reload_cases/${BASE_ID}"
    cp -a "$PG/reload_cases/${BASE_SNAP}/." "$PG/reload_cases/${BASE_ID}/"
    echo "staged ${BASE_SNAP} -> ${BASE_ID}"
    return 0
  fi
  if [[ -f "$PG/reload_cases/${BASE_ID}/Air_rld.xml" ]]; then
    echo "reuse reload_cases/${BASE_ID}"
    return 0
  fi
  echo "WARN: missing fb08 snapshot ${BASE_SNAP}; baseline probe may fail" >&2
}

ensure_plate1p5
ensure_fb08
cp -a "$PG/reload_cases" "$P3/"

run_probe() {
  local tag="$1"
  local case_id="$2"
  local dp_plate_arg="${3:-}"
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

  set +e
  # shellcheck disable=SC2086
  ./test_3d_aphi_ck_team7_native_geometry_bz_reference_probe \
    --team7-dp=0.003 --team7-air=legacy --team7-reload-case="${case_id}" \
    ${dp_plate_arg} \
    2>&1 | tee "$NR/logs/p3_R3_diag_${tag}.log"
  set -e
  unset TEAM7_PLATE_JN TEAM7_SOLVE_AUDIT TEAM7_CONTACT_CENSUS \
    TEAM7_GMRES_TOL TEAM7_GMRES_MAX_OUTER TEAM7_DIAGNOSTIC_MAX_TRUE_REL

  rm -rf "$out/total"
  cp -a team7_native_bz_reference_report "$out/total"
  python3 "$NR/scripts/report_four_l2.py" \
    --a1-probe "$out/total/probe_A1_B1_Bz.csv" \
    --a2-probe "$out/total/probe_A2_B2_Bz.csv" \
    --a1-ref "$DIAG/TEAM7_Bz_A1_B1_reference_mT.csv" \
    --a2-ref "$DIAG/TEAM7_Bz_A2_B2_reference_mT.csv" \
    --label "R3_diag_${tag}" \
    --out "$out/four_l2.txt"
}

run_probe "plate3mm_fb08" "${BASE_ID}" ""
run_probe "plate1p5mm" "${PLATE_ID}" "--team7-dp-plate=0.0015"

LEGACY_ARG=()
if [[ -d "$LEGACY" ]]; then
  LEGACY_ARG=(--legacy-rep "$LEGACY")
fi
python3 "$NR/scripts/compare_R3_plate1p5_diag.py" \
  --rep "$REP" \
  "${LEGACY_ARG[@]}" \
  --out "$REP/COMPARE_DIAG.txt"

echo "===== R3 plate1p5 diagnose done ====="
cat "$REP/COMPARE_DIAG.txt"
echo "logs: $NR/logs/p3_R3_diag_plate3mm_fb08.log $NR/logs/p3_R3_diag_plate1p5mm.log"
