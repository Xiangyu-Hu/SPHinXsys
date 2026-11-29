#!/usr/bin/env bash
# Next-round kickoff: R0 → R0T → P1 (plan §6 first delivery).
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"
NR="$ROOT/docs/electromagnetic_aphi/pack/next_round"
bash "$NR/run_R0_reproduce_fb08.sh"
bash "$NR/run_R0T_tight.sh"
bash "$NR/run_P1_source_refs.sh"
echo "===== R0 + R0T + P1 all done ====="
ls -la "$NR/reports"
