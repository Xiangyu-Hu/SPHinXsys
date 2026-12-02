#!/usr/bin/env bash
# FROZEN production pass: TEAM7 fb08, default kernel probe, four L2 ≤10%.
# Marker: FROZEN_FB08_FOUR_L2_PASS.md
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT="$(cd "$HERE/../../../.." && pwd)"
NR="$ROOT/docs/electromagnetic_aphi/pack/next_round"
REF_DOCS="$NR/baselines/reference"
REF_TEST="$ROOT/tests/extra_source_and_tests/3d_examples/reference_data/team7"
PG="$ROOT/build/tests/extra_source_and_tests/3d_examples/particle_generation_em/bin"
P3="$ROOT/build/tests/extra_source_and_tests/3d_examples/test_3d_aphi_ck_team7_native_geometry_bz_reference_probe/bin"
CASE_SNAP=multires_legacy_dp3_l2_fb08
CASE_ID=multires_legacy_dp3_l2
OUT_DIR="${FROZEN_PASS_OUT:-$HERE/frozen_pass_out}"
GATE="${TEAM7_FOUR_L2_GATE:-0.10}"
mkdir -p "$OUT_DIR"

if [[ -f /opt/intel/oneapi/setvars.sh ]]; then
  # shellcheck disable=SC1091
  source /opt/intel/oneapi/setvars.sh >/dev/null 2>&1 || true
fi
export ONEAPI_DEVICE_SELECTOR="${ONEAPI_DEVICE_SELECTOR:-cuda:1}"

A1_REF="$REF_TEST/TEAM7_Bz_A1_B1_reference_mT.csv"
A2_REF="$REF_TEST/TEAM7_Bz_A2_B2_reference_mT.csv"
if [[ ! -f "$A1_REF" ]]; then
  A1_REF="$REF_DOCS/TEAM7_Bz_A1_B1_reference_mT.csv"
  A2_REF="$REF_DOCS/TEAM7_Bz_A2_B2_reference_mT.csv"
fi
REPORT_PY="$NR/scripts/report_four_l2.py"
if [[ ! -f "$REPORT_PY" ]]; then
  echo "ERROR: missing $REPORT_PY" >&2
  exit 1
fi

cd "$ROOT/build"
cmake -S "$ROOT" -B "$ROOT/build" >/dev/null
cmake --build . --target test_3d_aphi_ck_team7_native_geometry_bz_reference_probe -j

if [[ ! -d "$PG/reload_cases/${CASE_SNAP}" ]]; then
  echo "ERROR: missing reload snapshot $PG/reload_cases/${CASE_SNAP}" >&2
  echo "Generate via particle_generation_em or copy fb08 reload_cases into that path." >&2
  exit 1
fi

mkdir -p "$PG/reload_cases/${CASE_ID}"
cp -a "$PG/reload_cases/${CASE_SNAP}/." "$PG/reload_cases/${CASE_ID}/"
cp -a "$PG/reload_cases" "$P3/"
cd "$P3"
mkdir -p "$P3/reload_cases/${CASE_ID}"
cp -a "$PG/reload_cases/${CASE_ID}/." "$P3/reload_cases/${CASE_ID}/"

# Production defaults only — strip all diagnostic levers.
unset TEAM7_PROBE_SAMPLE TEAM7_PROBE_RESAMPLE || true
unset TEAM7_PHI_FREE_INSULATION TEAM7_SHELL_A_TAU_BC || true
unset TEAM7_PLATE_SIGMA TEAM7_PLATE_SIGMA_SCALE || true
unset TEAM7_PLATE_TOPFACE_SIGMA_SCALE TEAM7_PLATE_BULK_SIGMA_SCALE || true
unset TEAM7_TOPFACE_REACTION_PHASE_DEG TEAM7_PLATE_TOPFACE_SHELL_M || true
unset TEAM7_GRAD_PHI_COUPLING TEAM7_DIV_SIGMA_A_COUPLING || true
unset TEAM7_PLATE_H_MATCH_AIR || true
export TEAM7_GMRES_TOL=5e-3
export TEAM7_GMRES_MAX_OUTER=200
export TEAM7_DIAGNOSTIC_MAX_TRUE_REL=0.01

{
  echo "FROZEN_FB08_FOUR_L2_PASS"
  echo "gate=${GATE}"
  echo "case_snap=${CASE_SNAP} alias=${CASE_ID}"
  env | grep -E '^TEAM7_' | sort || true
} | tee "$OUT_DIR/env_snapshot.txt"

set +e
./test_3d_aphi_ck_team7_native_geometry_bz_reference_probe \
  --team7-dp=0.003 --team7-air=legacy --team7-reload-case="${CASE_ID}" \
  2>&1 | tee "$OUT_DIR/solve.log"
rc=${PIPESTATUS[0]}
set -e

rm -rf "$OUT_DIR/total"
cp -a team7_native_bz_reference_report "$OUT_DIR/total"

python3 "$REPORT_PY" \
  --a1-probe "$OUT_DIR/total/probe_A1_B1_Bz.csv" \
  --a2-probe "$OUT_DIR/total/probe_A2_B2_Bz.csv" \
  --a1-ref "$A1_REF" \
  --a2-ref "$A2_REF" \
  --label "FROZEN_fb08_four_l2_pass" \
  --out "$OUT_DIR/four_l2.txt" \
  --gate "$GATE"
gate_rc=$?

if ! grep -q 'team7_probe_sample_mode=kernel' "$OUT_DIR/solve.log"; then
  echo "ERROR: expected team7_probe_sample_mode=kernel" >&2
  exit 1
fi

{
  echo "===== FROZEN fb08 four-L2 pass ====="
  cat "$OUT_DIR/four_l2.txt"
  echo "solver_rc=${rc} gate_rc=${gate_rc} gate=${GATE}"
  grep 'team7_probe_sample_mode=' "$OUT_DIR/solve.log" | head -3
} | tee "$OUT_DIR/COMPARE.txt"

if [[ "$rc" -ne 0 || "$gate_rc" -ne 0 ]]; then
  echo "FAIL: frozen pass did not clear four-L2≤${GATE}" >&2
  exit 1
fi
echo "===== PASS: $OUT_DIR ====="
