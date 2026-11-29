#!/usr/bin/env bash
# P2: const-A insulator Track-3 — free-insulation Neumann on/off × two dp.
# Weight w=1/h (dp-invariant); MMS scale_alpha should stay O(1); tiny φ-gauge.
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"
PACK="$ROOT/docs/electromagnetic_aphi/pack"
NR="$PACK/next_round"
REP="$NR/reports/P2_const_a"
BIN_DIR="$ROOT/build/tests/extra_source_and_tests/3d_examples/test_3d_aphi_ck_const_a_insulator_phi/bin"
mkdir -p "$NR/logs" "$REP"

if [[ -f /opt/intel/oneapi/setvars.sh ]]; then
  # shellcheck disable=SC1091
  source /opt/intel/oneapi/setvars.sh >/dev/null 2>&1 || true
fi
export ONEAPI_DEVICE_SELECTOR="${ONEAPI_DEVICE_SELECTOR:-cuda:gpu}"

cd "$ROOT/build"
cmake --build . --target test_3d_aphi_ck_const_a_insulator_phi -j

if [[ ! -x "$BIN_DIR/test_3d_aphi_ck_const_a_insulator_phi" ]]; then
  echo "ERROR: missing binary $BIN_DIR/test_3d_aphi_ck_const_a_insulator_phi" >&2
  exit 1
fi

MATRIX="$REP/matrix.csv"
echo "case_id,dp,free_insulation,free_alpha,free_core_rms_j_ratio,free_shell_rms_j_ratio,free_surf_jn_rms_ratio,free_face_jn_rms_ratio,free_edge_jn_rms_ratio,free_phi_rel,free_ok,passed,note" >"$MATRIX"
: >"$REP/recommended_TEAM7_PHI_FREE_SCALE.txt"

run_one() {
  local case_id="$1"
  local dp="$2"
  local free="$3" # 0|1
  local out="$REP/${case_id}"
  mkdir -p "$out"
  export S3_DP="$dp"
  export S3_REPORT_DIR="$out"
  unset S3_FREE_INSULATION S3_FORCE_TRACK3 S3_RUN_TRACK3 S3_NEUMANN_SCALE || true
  if [[ "$free" == "1" ]]; then
    export S3_FREE_INSULATION=1
  else
    export S3_FORCE_TRACK3=1
  fi
  export S3_MAX_CORE_J_RATIO="${S3_MAX_CORE_J_RATIO:-0.05}"
  # Defaults leave shell/Jn gates to the binary (aligned to MMS shell); only pin core here.
  unset S3_MAX_FREE_SHELL_J_RATIO S3_MAX_FREE_SURF_JN_RATIO S3_MAX_FREE_PHI_REL || true
  if [[ "$free" != "1" ]]; then
    export S3_MAX_FREE_SHELL_J_RATIO=1.0
    export S3_MAX_FREE_SURF_JN_RATIO=1.0
    export S3_MAX_FREE_PHI_REL=1.0
  fi

  cd "$BIN_DIR"
  set +e
  ./test_3d_aphi_ck_const_a_insulator_phi 2>&1 | tee "$NR/logs/p2_${case_id}.log"
  local rc=${PIPESTATUS[0]}
  set -e

  local note="control_no_neumann"
  [[ "$free" == "1" ]] && note="free_insulation_neumann_scaled"
  if [[ -f "$out/summary.csv" ]]; then
    local row
    row="$(tail -n 1 "$out/summary.csv")"
    # see test summary header: free_core=12 ... free_alpha=22 free_ok=30 passed=31
    local free_core free_shell free_surf free_face free_edge free_phi free_alpha free_ok passed
    free_core="$(echo "$row" | awk -F, '{print $12}')"
    free_shell="$(echo "$row" | awk -F, '{print $13}')"
    free_phi="$(echo "$row" | awk -F, '{print $14}')"
    free_surf="$(echo "$row" | awk -F, '{print $16}')"
    free_face="$(echo "$row" | awk -F, '{print $17}')"
    free_edge="$(echo "$row" | awk -F, '{print $18}')"
    free_alpha="$(echo "$row" | awk -F, '{print $22}')"
    free_ok="$(echo "$row" | awk -F, '{print $30}')"
    passed="$(echo "$row" | awk -F, '{print $31}')"
    echo "${case_id},${dp},${free},${free_alpha},${free_core},${free_shell},${free_surf},${free_face},${free_edge},${free_phi},${free_ok},${passed},${note}" >>"$MATRIX"
    if [[ "$free" == "1" ]]; then
      echo "${free_alpha}  # from ${case_id}" >>"$REP/recommended_TEAM7_PHI_FREE_SCALE.txt"
    fi
  else
    echo "${case_id},${dp},${free},,,,,,,,,${rc},${note}_no_summary" >>"$MATRIX"
  fi
  unset S3_DP S3_REPORT_DIR S3_FREE_INSULATION S3_FORCE_TRACK3 S3_MAX_FREE_SHELL_J_RATIO S3_MAX_FREE_SURF_JN_RATIO
  return 0
}

run_one "dp050_off" "0.05" "0"
run_one "dp050_on"  "0.05" "1"
run_one "dp025_off" "0.025" "0"
run_one "dp025_on"  "0.025" "1"

echo "===== P2 const-A free insulation matrix ====="
column -t -s, "$MATRIX" 2>/dev/null || cat "$MATRIX"
echo "Wrote $MATRIX"
echo "Recommended TEAM7 scales:"
cat "$REP/recommended_TEAM7_PHI_FREE_SCALE.txt" || true
echo "Logs under $NR/logs/p2_*.log"
