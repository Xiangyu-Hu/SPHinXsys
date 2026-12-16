#!/usr/bin/env bash
# Usage: run_b3.sh <L1|L2|L3|L4|L5> <gpu_fp32|cpu_fp32|cpu_fp64> <benchmark|validate|showcase|smoke> [END_TIME]
# PH/dp: L1=5,L2=10,L3=20,L4=40,L5=80; default End_Time=0.5; smoke default 0.05
# R5: build_*_r5, EXPECT_BACKEND, GPU_PAPER_NUM_THREADS, post_validate.
# Limited diagnostic: default L2 (usable neighbor level) + L3 (earliest instability) only; no L4/L5 long runs.
set -eo pipefail
LEVEL=${1:?level L1..L5}
DEVICE=${2:?device gpu_fp32|cpu_fp32|cpu_fp64}
MODE=${3:?mode benchmark|validate|showcase|smoke}
ROOT=${ROOT:-${GPU_PAPER_ROOT:-/home/yongchuan/SPHinXsys-gpu-paper}}
DISC=${DISC:-$ROOT/docs/gpu_paper_discussion}
case "$LEVEL" in
  L1) DH=5 ;;
  L2) DH=10 ;;
  L3) DH=20 ;;
  L4) DH=40 ;;
  L5) DH=80 ;;
  *) echo "bad LEVEL=$LEVEL"; exit 2 ;;
esac
case "$DEVICE" in
  gpu_fp32)
    EXPECT_BACKEND=gpu
    BINDIR=$ROOT/build_gpu_fp32_r5/tests/extra_source_and_tests/3d_examples/test_3d_gpu_paper_b3_twisting_column/bin
    [[ -x "$BINDIR/test_3d_gpu_paper_b3_twisting_column" ]] || \
      BINDIR=$ROOT/build/tests/extra_source_and_tests/3d_examples/test_3d_gpu_paper_b3_twisting_column/bin
    NEED_ONEAPI=1
    ;;
  cpu_fp32)
    EXPECT_BACKEND=cpu
    BINDIR=$ROOT/build_cpu_fp32_r5/tests/extra_source_and_tests/3d_examples/test_3d_gpu_paper_b3_twisting_column/bin
    [[ -x "$BINDIR/test_3d_gpu_paper_b3_twisting_column" ]] || \
      BINDIR=$ROOT/build_cpu_fp32/tests/extra_source_and_tests/3d_examples/test_3d_gpu_paper_b3_twisting_column/bin
    NEED_ONEAPI=0
    ;;
  cpu_fp64)
    EXPECT_BACKEND=cpu
    BINDIR=$ROOT/build_cpu_fp64/tests/extra_source_and_tests/3d_examples/test_3d_gpu_paper_b3_twisting_column/bin
    NEED_ONEAPI=0
    ;;
  *) echo "bad DEVICE=$DEVICE"; exit 2 ;;
esac
BIN=$BINDIR/test_3d_gpu_paper_b3_twisting_column

VTP=0
case "$MODE" in
  benchmark)
    END_TIME=${4:-0.5}
    SCHED=$DISC/results/B3_twisting_column/schedules/B3_benchmark_T0p5_bound.json
    ;;
  validate)
    END_TIME=${4:-0.5}
    SCHED=$DISC/results/B3_twisting_column/schedules/B3_validate_T0p5_bound.json
    ;;
  showcase)
    END_TIME=${4:-0.5}
    SCHED=$DISC/results/B3_twisting_column/schedules/B3_validate_T0p5_bound.json
    if [[ "$DEVICE" == "gpu_fp32" ]]; then VTP=1; fi
    ;;
  smoke)
    END_TIME=${4:-0.05}
    SCHED=$DISC/results/B3_twisting_column/schedules/B3_benchmark_T0p5_bound.json
    ;;
  *) echo "bad MODE=$MODE"; exit 2 ;;
esac

RUN_SUFFIX=${RUN_SUFFIX:-r01}
THREAD_TAG=""
if [[ -n "${GPU_PAPER_NUM_THREADS:-}" ]]; then
  THREAD_TAG=_t${GPU_PAPER_NUM_THREADS}
fi
RUN_ID=B3_${LEVEL}_${DEVICE}_${MODE}${THREAD_TAG}_${RUN_SUFFIX}
RUN=$DISC/results/B3_twisting_column/runs/$RUN_ID
LOG=$DISC/logs/gp_B3_${LEVEL}_${DEVICE}_${MODE}${THREAD_TAG}_${RUN_SUFFIX}.log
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
export GPU_PAPER_SCHEDULE_JSON=$SCHED

{
  echo "START:$(date -Is)"
  echo "RUN_ID=$RUN_ID LEVEL=$LEVEL DEVICE=$DEVICE MODE=$MODE PH_over_dp=$DH VTP=$VTP End_Time=$END_TIME GPU_PAPER_NUM_THREADS=${GPU_PAPER_NUM_THREADS:-unset}"
  echo "BIN=$BIN"
  echo "RUN_DIR=$RUN"
  echo "NOTE: nu=0.45 source config; not ENOG nu-matched; R5 limited diag (no L4/L5 by default)"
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
