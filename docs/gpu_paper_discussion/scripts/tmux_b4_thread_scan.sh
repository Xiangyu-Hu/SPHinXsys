#!/usr/bin/env bash
# Launch B4 L4 CPU thread scan inside tmux (survives SSH/Cursor disconnect).
# Usage:
#   bash tmux_b4_thread_scan.sh              # threads 1 8 16 32 64
#   bash tmux_b4_thread_scan.sh 8 16 32 64   # skip t=1
# Session: gp_b4_tscan
set -euo pipefail
ROOT=${GPU_PAPER_ROOT:-/home/yongchuan/SPHinXsys-gpu-paper}
DISC=$ROOT/docs/gpu_paper_discussion
SESSION=${TMUX_SESSION:-gp_b4_tscan}
THREADS=("$@")
if [[ ${#THREADS[@]} -eq 0 ]]; then
  THREADS=(1 8 16 32 64)
fi

WRAPPER=$DISC/logs/tmux_${SESSION}_wrapper.sh
mkdir -p "$DISC/logs"
cat >"$WRAPPER" <<EOF
#!/usr/bin/env bash
set +u
source /opt/intel/oneapi/setvars.sh --force >/dev/null 2>&1 || true
set -euo pipefail
DISC="$DISC"
echo "START_SCAN:\$(date -Is) threads=${THREADS[*]}"
for t in ${THREADS[*]}; do
  echo "==== THREAD \$t \$(date -Is) ===="
  GPU_PAPER_NUM_THREADS=\$t RUN_SUFFIX=scan01 \\
    bash "\$DISC/scripts/run_b4.sh" L4 cpu_fp32 benchmark 1.0
done
echo "DONE_SCAN:\$(date -Is)"
EOF
chmod +x "$WRAPPER"

if tmux has-session -t "$SESSION" 2>/dev/null; then
  echo "FATAL: tmux session '$SESSION' already exists. Attach: tmux attach -t $SESSION"
  exit 1
fi

# Kill accidental foreground B4 cpu scan if user confirms via env
if [[ "${KILL_FOREGROUND_B4:-0}" == "1" ]]; then
  pkill -f 'test_3d_gpu_paper_b4_passive_cantilever' || true
  sleep 2
fi

tmux new-session -d -s "$SESSION" "$WRAPPER"
echo "started tmux session: $SESSION"
echo "  attach:  tmux attach -t $SESSION"
echo "  logs:    $DISC/logs/gp_B4_L4_cpu_fp32_benchmark_t*_scan01.log"
echo "  threads: ${THREADS[*]}"
