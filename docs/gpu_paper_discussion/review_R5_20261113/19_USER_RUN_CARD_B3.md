# User run card #19 — B3 twisting column limited diagnosis (foreground)

**Do not run L4/L5.** Short foreground runs only.

```bash
source /opt/intel/oneapi/setvars.sh --force
export CUDA_VISIBLE_DEVICES=1
ROOT=/home/yongchuan/SPHinXsys-gpu-paper
DISC=$ROOT/docs/gpu_paper_discussion
```

## 1. Build

```bash
ninja -C $ROOT/build_gpu_fp32_r5 test_3d_gpu_paper_b3_twisting_column
ninja -C $ROOT/build_cpu_fp32_r5 test_3d_gpu_paper_b3_twisting_column
# L3 CPU64 cross-check (if tree already present)
ninja -C $ROOT/build_cpu_fp64 test_3d_gpu_paper_b3_twisting_column
```

## 2. L2 adjacent viable tier (smoke + benchmark)

```bash
RUN_SUFFIX=m2diag01 bash $DISC/scripts/run_b3.sh L2 gpu_fp32 smoke
GPU_PAPER_NUM_THREADS=64 RUN_SUFFIX=m2diag01 bash $DISC/scripts/run_b3.sh L2 cpu_fp32 smoke

RUN_SUFFIX=m2diag01 bash $DISC/scripts/run_b3.sh L2 gpu_fp32 benchmark
GPU_PAPER_NUM_THREADS=64 RUN_SUFFIX=m2diag01 bash $DISC/scripts/run_b3.sh L2 cpu_fp32 benchmark
```

## 3. L3 earliest instability + CPU64 cross-check

```bash
RUN_SUFFIX=m2diag01 bash $DISC/scripts/run_b3.sh L3 gpu_fp32 benchmark
GPU_PAPER_NUM_THREADS=64 RUN_SUFFIX=m2diag01 bash $DISC/scripts/run_b3.sh L3 cpu_fp32 benchmark
RUN_SUFFIX=m2diag01 bash $DISC/scripts/run_b3.sh L3 cpu_fp64 benchmark
```

## Results — **limited diagnosis complete** (2026-11-18)

L2 PASS; L3 FP32 `timestep_collapse` retained; L3 CPU64 PASS. See `18_M3_B3_LIMITED_DIAG.md`.