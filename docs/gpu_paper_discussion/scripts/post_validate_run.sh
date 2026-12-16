#!/usr/bin/env bash
# Post-run hard gate (R5 E03/E04). Source or call after EXIT is written.
# Usage: post_validate_run.sh <run_dir> <log_path> <sim_rc>
# Env: GPU_PAPER_SKIP_VALIDATE=1 to bypass (debug only)
set -euo pipefail
RUN_DIR=${1:?run_dir}
LOG=${2:?log}
SIM_RC=${3:?sim_rc}
SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
VALIDATOR=$SCRIPT_DIR/validate_run_outputs.py

if [[ "${GPU_PAPER_SKIP_VALIDATE:-0}" == "1" ]]; then
  echo "WARN: GPU_PAPER_SKIP_VALIDATE=1 — skipping validate" | tee -a "$LOG"
  exit "$SIM_RC"
fi

if [[ ! -f "$VALIDATOR" ]]; then
  echo "FATAL: missing $VALIDATOR" | tee -a "$LOG"
  exit 2
fi

set +e
python3 "$VALIDATOR" "$RUN_DIR" --log "$LOG" 2>&1 | tee -a "$LOG"
val_rc=${PIPESTATUS[0]}
set -e

if [[ "$SIM_RC" -ne 0 ]]; then
  echo "VALIDATE: skipped_fail_propagation sim_rc=$SIM_RC val_rc=$val_rc" | tee -a "$LOG"
  exit "$SIM_RC"
fi
if [[ "$val_rc" -ne 0 ]]; then
  echo "VALIDATE:FAIL rc=$val_rc (overriding EXIT:0)" | tee -a "$LOG"
  exit "$val_rc"
fi
echo "VALIDATE:PASS" | tee -a "$LOG"
exit 0
