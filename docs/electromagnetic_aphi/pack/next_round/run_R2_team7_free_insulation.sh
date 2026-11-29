#!/usr/bin/env bash
# R2: TEAM7 fb08 reload — plate free-insulation Neumann on/off (four L2 + plate Jn).
# Run after P2 box gate (run_P2_const_a_free_insulation.sh).
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"
PACK="$ROOT/docs/electromagnetic_aphi/pack"
NR="$PACK/next_round"
DIAG="$PACK/diagnostics"
PG="$ROOT/build/tests/extra_source_and_tests/3d_examples/particle_generation_em/bin"
P3="$ROOT/build/tests/extra_source_and_tests/3d_examples/test_3d_aphi_ck_team7_native_geometry_bz_reference_probe/bin"
CASE_SNAP=multires_legacy_dp3_l2_fb08
CASE_ID=multires_legacy_dp3_l2
REP="$NR/reports/R2_fb08_free_insulation"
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

cp -a "$PG/reload_cases/${CASE_SNAP}/." "$PG/reload_cases/${CASE_ID}/"
cp -a "$PG/reload_cases" "$P3/"

run_probe() {
  local tag="$1" # off|on
  local out="$REP/${tag}"
  mkdir -p "$out"
  cd "$P3"
  export TEAM7_PLATE_JN=1
  export TEAM7_GMRES_TOL=5e-3
  export TEAM7_GMRES_MAX_OUTER=200
  export TEAM7_DIAGNOSTIC_MAX_TRUE_REL=0.01
  local scale_override="${TEAM7_PHI_FREE_SCALE:-}"
  unset TEAM7_PHI_FREE_INSULATION TEAM7_PHI_FREE_SCALE || true
  if [[ "$tag" == "on" ]]; then
    export TEAM7_PHI_FREE_INSULATION=1
    if [[ -n "$scale_override" ]]; then
      export TEAM7_PHI_FREE_SCALE="$scale_override"
    elif [[ -f "$NR/reports/P2_const_a/recommended_TEAM7_PHI_FREE_SCALE.txt" ]]; then
      TEAM7_PHI_FREE_SCALE="$(awk '/^[#]/ {next} NF{v=$1} END{print v}' "$NR/reports/P2_const_a/recommended_TEAM7_PHI_FREE_SCALE.txt")"
      export TEAM7_PHI_FREE_SCALE
    fi
    export TEAM7_PHI_FREE_SCALE="${TEAM7_PHI_FREE_SCALE:-1}"
    # Guard: pre-w=1/h fits were O(10^3–10^5); those must not be reused with w=1/h.
    awk -v s="$TEAM7_PHI_FREE_SCALE" 'BEGIN{exit !(s+0 > 100)}' && {
      echo "WARN: TEAM7_PHI_FREE_SCALE=${TEAM7_PHI_FREE_SCALE} looks like legacy V/h alpha; clamping to 1"
      export TEAM7_PHI_FREE_SCALE=1
    }
    echo "R2 using TEAM7_PHI_FREE_SCALE=${TEAM7_PHI_FREE_SCALE}"
  fi
  set +e
  ./test_3d_aphi_ck_team7_native_geometry_bz_reference_probe \
    --team7-dp=0.003 --team7-air=legacy --team7-reload-case="${CASE_ID}" \
    2>&1 | tee "$NR/logs/p2_R2_fb08_${tag}.log"
  set -e
  unset TEAM7_PLATE_JN TEAM7_GMRES_TOL TEAM7_GMRES_MAX_OUTER TEAM7_DIAGNOSTIC_MAX_TRUE_REL TEAM7_PHI_FREE_INSULATION

  rm -rf "$out/total"
  cp -a team7_native_bz_reference_report "$out/total"

  python3 "$NR/scripts/report_four_l2.py" \
    --a1-probe "$out/total/probe_A1_B1_Bz.csv" \
    --a2-probe "$out/total/probe_A2_B2_Bz.csv" \
    --a1-ref "$DIAG/TEAM7_Bz_A1_B1_reference_mT.csv" \
    --a2-ref "$DIAG/TEAM7_Bz_A2_B2_reference_mT.csv" \
    --label "R2_fb08_${tag}" \
    --out "$out/four_l2.txt"
}

run_probe off
run_probe on

{
  echo "===== R2 off (baseline, no plate Neumann) ====="
  cat "$REP/off/four_l2.txt"
  echo
  echo "===== R2 on (TEAM7_PHI_FREE_INSULATION=1) ====="
  cat "$REP/on/four_l2.txt"
  echo
  echo "----- plate_jn off -----"
  cat "$REP/off/total/plate_jn_stats.csv" 2>/dev/null || echo "(missing)"
  echo "----- plate_jn on -----"
  cat "$REP/on/total/plate_jn_stats.csv" 2>/dev/null || echo "(missing)"
} | tee "$REP/COMPARE.txt"

echo "===== R2 done ====="
echo "Compare: $REP/COMPARE.txt"
