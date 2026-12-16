#!/usr/bin/env bash
# Usage: run_a4_validate.sh <L1|L2|L3> <gpu_fp32|cpu_fp32|cpu_fp64> [validate|smoke]
# A4 two-phase dambreak: End_Time=10 (tau=10, H=g=1); LH/dp = 20/40/80
# R5: build_*_r5, EXPECT_BACKEND, GPU_PAPER_NUM_THREADS, post_validate.
set -eo pipefail
LEVEL=${1:?level L1/L2/L3}
DEVICE=${2:?device gpu_fp32|cpu_fp32|cpu_fp64}
MODE=${3:-validate}
ROOT=${ROOT:-${GPU_PAPER_ROOT:-/home/yongchuan/SPHinXsys-gpu-paper}}
DISC=${DISC:-$ROOT/docs/gpu_paper_discussion}
case "$LEVEL" in
  L1) DH=20 ;;
  L2) DH=40 ;;
  L3) DH=80 ;;
  *) echo "bad LEVEL=$LEVEL"; exit 2 ;;
esac
case "$DEVICE" in
  gpu_fp32)
    EXPECT_BACKEND=gpu
    BINDIR=$ROOT/build_gpu_fp32_r5/tests/extra_source_and_tests/2d_examples/test_2d_gpu_paper_a4_two_phase_dambreak/bin
    [[ -x "$BINDIR/test_2d_gpu_paper_a4_two_phase_dambreak" ]] || \
      BINDIR=$ROOT/build/tests/extra_source_and_tests/2d_examples/test_2d_gpu_paper_a4_two_phase_dambreak/bin
    if [[ "$LEVEL" == "L2" && "$MODE" == "validate" ]]; then VTP=1; else VTP=0; fi
    NEED_ONEAPI=1
    ;;
  cpu_fp32)
    EXPECT_BACKEND=cpu
    BINDIR=$ROOT/build_cpu_fp32_r5/tests/extra_source_and_tests/2d_examples/test_2d_gpu_paper_a4_two_phase_dambreak/bin
    [[ -x "$BINDIR/test_2d_gpu_paper_a4_two_phase_dambreak" ]] || \
      BINDIR=$ROOT/build_cpu_fp32/tests/extra_source_and_tests/2d_examples/test_2d_gpu_paper_a4_two_phase_dambreak/bin
    VTP=0
    NEED_ONEAPI=0
    ;;
  cpu_fp64)
    EXPECT_BACKEND=cpu
    BINDIR=$ROOT/build_cpu_fp64/tests/extra_source_and_tests/2d_examples/test_2d_gpu_paper_a4_two_phase_dambreak/bin
    VTP=0
    NEED_ONEAPI=0
    ;;
  *) echo "bad DEVICE=$DEVICE"; exit 2 ;;
esac
BIN=$BINDIR/test_2d_gpu_paper_a4_two_phase_dambreak

case "$MODE" in
  validate) END_TIME=${GPU_PAPER_END_TIME:-10} ;;
  smoke) END_TIME=${GPU_PAPER_END_TIME:-0.2}; VTP=0 ;;
  *) echo "bad MODE=$MODE"; exit 2 ;;
esac

RUN_SUFFIX=${RUN_SUFFIX:-r01}
THREAD_TAG=""
if [[ -n "${GPU_PAPER_NUM_THREADS:-}" ]]; then
  THREAD_TAG=_t${GPU_PAPER_NUM_THREADS}
fi
RUN_ID=A4_${LEVEL}_${DEVICE}_${MODE}${THREAD_TAG}_${RUN_SUFFIX}
RUN=$DISC/results/A4_two_phase_dambreak/runs/$RUN_ID
LOG=$DISC/logs/gp_A4_${LEVEL}_${DEVICE}_${MODE}${THREAD_TAG}_${RUN_SUFFIX}.log
mkdir -p "$RUN" "$(dirname "$LOG")"

if [[ ! -x "$BIN" ]]; then
  echo "missing binary: $BIN" | tee "$LOG"
  echo "EXIT:127" | tee -a "$LOG"
  exit 127
fi

if [[ "$NEED_ONEAPI" == "1" ]]; then
  set +u
  # shellcheck disable=SC1091
  source /opt/intel/oneapi/setvars.sh --force >/dev/null 2>&1 || true
  set -eo pipefail
  export CUDA_VISIBLE_DEVICES=${CUDA_VISIBLE_DEVICES:-1}
fi

export GPU_PAPER_RUN_ID=$RUN_ID
export GPU_PAPER_MODE=$MODE
export GPU_PAPER_RUN_DIR=$RUN
export GPU_PAPER_EXPECT_BACKEND=${EXPECT_BACKEND:-}
export GPU_PAPER_END_TIME=$END_TIME
export GPU_PAPER_DH_OVER_DP=$DH
export GPU_PAPER_ENABLE_VTP=$VTP
export GPU_PAPER_SCHEDULE_JSON=$DISC/results/A4_two_phase_dambreak/schedules/A4_validate_T10_bound.json

{
  echo "START:$(date -Is)"
  echo "RUN_ID=$RUN_ID LEVEL=$LEVEL DEVICE=$DEVICE MODE=$MODE LH_over_dp=$DH VTP=$VTP END_TIME=$END_TIME(tau) GPU_PAPER_NUM_THREADS=${GPU_PAPER_NUM_THREADS:-unset}"
  echo "BIN=$BIN"
  echo "RUN_DIR=$RUN"
  echo "NOTE: CK geometry DL=5.3H DH=2H probe y=0.2H — not paper-matched; backend consistency only"
  ls -la "$BIN"
} | tee "$LOG"

cd "$BINDIR"
set +e
if command -v stdbuf >/dev/null 2>&1; then
  stdbuf -oL -eL "$BIN" 2>&1 | tee -a "$LOG"
  rc=${PIPESTATUS[0]}
else
  "$BIN" 2>&1 | tee -a "$LOG"
  rc=${PIPESTATUS[0]}
fi
set -e
echo "EXIT:${rc}" | tee -a "$LOG"
DISC_SCRIPTS="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
set +e
bash "$DISC_SCRIPTS/post_validate_run.sh" "$RUN" "$LOG" "$rc"
exit $?
