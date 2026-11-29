#!/usr/bin/env bash
# P3: 19 mm slab Ay Dirichlet BVP — three dp (6, 3, 1.5 mm).
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"
NR="$ROOT/docs/electromagnetic_aphi/pack/next_round"
REP="$NR/reports/P3_slab_solve"
BIN_DIR="$ROOT/build/tests/extra_source_and_tests/3d_examples/test_3d_aphi_ck_slab_harmonic_solve_ay/bin"
mkdir -p "$NR/logs" "$REP"

if [[ -f /opt/intel/oneapi/setvars.sh ]]; then
  # shellcheck disable=SC1091
  source /opt/intel/oneapi/setvars.sh >/dev/null 2>&1 || true
fi
export ONEAPI_DEVICE_SELECTOR="${ONEAPI_DEVICE_SELECTOR:-cuda:gpu}"

cd "$ROOT/build"
# Ensure target is known to CMake (new subdirectory).
cmake "$ROOT" >/dev/null
cmake --build . --target test_3d_aphi_ck_slab_harmonic_solve_ay -j

if [[ ! -x "$BIN_DIR/test_3d_aphi_ck_slab_harmonic_solve_ay" ]]; then
  echo "ERROR: missing $BIN_DIR/test_3d_aphi_ck_slab_harmonic_solve_ay" >&2
  exit 1
fi

MATRIX="$REP/matrix.csv"
echo "case_id,dp_mm,particles,true_rel,rms_ay_rel,rms_bx_rel,rms_jy_rel,power_rel,converged,passed" >"$MATRIX"

run_one() {
  local case_id="$1"
  local dp="$2"
  local out="$REP/${case_id}"
  mkdir -p "$out"
  export S4_DP="$dp"
  export S4_D=0.019
  export S4_REPORT_DIR="$out"
  # Plan internal ref: finest ≤5%; coarser allowed looser via env override in script defaults below.
  export S4_MAX_BX_REL="${S4_MAX_BX_REL:-0.20}"
  export S4_MAX_JY_REL="${S4_MAX_JY_REL:-0.20}"
  export S4_MAX_POWER_REL="${S4_MAX_POWER_REL:-0.20}"
  if [[ "$case_id" == "dp1p5mm" ]]; then
    export S4_MAX_BX_REL="${S4_MAX_BX_REL_FINE:-0.05}"
    export S4_MAX_JY_REL="${S4_MAX_JY_REL_FINE:-0.05}"
    export S4_MAX_POWER_REL="${S4_MAX_POWER_REL_FINE:-0.05}"
  fi

  cd "$BIN_DIR"
  set +e
  ./test_3d_aphi_ck_slab_harmonic_solve_ay 2>&1 | tee "$NR/logs/p3_${case_id}.log"
  set -e

  if [[ -f "$out/summary.csv" ]]; then
    local row
    row="$(tail -n 1 "$out/summary.csv")"
    # summary: dp,d,...,true_rel,rms_ay,rms_bx,rms_jy,power_num,power_ref,power_rel,converged,passed,...
    local true_rel ay bx jy pow converged passed particles
    particles="$(echo "$row" | awk -F, '{print $4}')"
    true_rel="$(echo "$row" | awk -F, '{print $9}')"
    ay="$(echo "$row" | awk -F, '{print $10}')"
    bx="$(echo "$row" | awk -F, '{print $11}')"
    jy="$(echo "$row" | awk -F, '{print $12}')"
    pow="$(echo "$row" | awk -F, '{print $15}')"
    converged="$(echo "$row" | awk -F, '{print $16}')"
    passed="$(echo "$row" | awk -F, '{print $17}')"
    local dp_mm
    dp_mm="$(python3 -c "print($dp*1000)")"
    echo "${case_id},${dp_mm},${particles},${true_rel},${ay},${bx},${jy},${pow},${converged},${passed}" >>"$MATRIX"
  fi
  unset S4_DP S4_REPORT_DIR S4_MAX_BX_REL S4_MAX_JY_REL S4_MAX_POWER_REL
}

run_one "dp6mm"   "0.006"
run_one "dp3mm"   "0.003"
run_one "dp1p5mm" "0.0015"

echo "===== P3 slab solve matrix ====="
column -t -s, "$MATRIX" 2>/dev/null || cat "$MATRIX"
echo "Wrote $MATRIX"
