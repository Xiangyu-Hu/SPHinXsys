# User run card #3 — B4 thread pinning + sweep; then B2 smoke

AI updated: `GPU_PAPER_NUM_THREADS` → TBB; B4 writes `tbb_max_allowed_parallelism`. Compile/run on this machine.

## 0. Environment

```bash
source /opt/intel/oneapi/setvars.sh --force
export CUDA_VISIBLE_DEVICES=1
ROOT=/home/yongchuan/SPHinXsys-gpu-paper
DISC=$ROOT/docs/gpu_paper_discussion
```

---

## 1. Build (required)

```bash
ninja -C $ROOT/build_cpu_fp32_r5 test_3d_gpu_paper_b4_passive_cantilever
ninja -C $ROOT/build_gpu_fp32_r5 test_3d_gpu_paper_b4_passive_cantilever
# If B2 binaries are stale, also:
ninja -C $ROOT/build_gpu_fp32_r5 test_3d_gpu_paper_b2_dambreak
ninja -C $ROOT/build_cpu_fp32_r5 test_3d_gpu_paper_b2_dambreak
```

Log should show: `[gpu_paper] TBB max_allowed_parallelism=...`

---

## 2. Formal CPU baseline: L4 ×3 @ 64 threads (priority)

~3×7 min ≈ **20–25 min**.

```bash
for s in r01 r02 r03; do
  GPU_PAPER_NUM_THREADS=64 RUN_SUFFIX=$s \
    bash $DISC/scripts/run_b4.sh L4 cpu_fp32 benchmark 1.0
done
```

Expected run_id: `B4_L4_cpu_fp32_benchmark_t64_r0*`, manifest has `tbb_max_allowed_parallelism=64`, `VALIDATE:PASS`.

(Optional) Re-tag GPU with group=64; not required—existing GPU×3 is usable.

---

## 3. Thread sweep (taskbook 1/8/16/32/64)

**Recommend one run per tier first** (~5×7 min ≈ 35 min); paste back before deciding ×3 per tier.

```bash
for t in 1 8 16 32 64; do
  GPU_PAPER_NUM_THREADS=$t RUN_SUFFIX=scan01 \
    bash $DISC/scripts/run_b4.sh L4 cpu_fp32 benchmark 1.0
done
```

---

## 4. B2 post-fix smoke (can stagger with §3; when GPU idle)

```bash
RUN_SUFFIX=m2gate01 bash $DISC/scripts/run_b2.sh L1 gpu_fp32 smoke 0.2
RUN_SUFFIX=m2gate01 bash $DISC/scripts/run_b2.sh L2 gpu_fp32 smoke 0.2
RUN_SUFFIX=m2gate01 bash $DISC/scripts/run_b2.sh L3 gpu_fp32 smoke 0.5
# CPU comparison short test
GPU_PAPER_NUM_THREADS=64 RUN_SUFFIX=m2gate01 \
  bash $DISC/scripts/run_b2.sh L1 cpu_fp32 smoke 0.2
```

Check: `EXIT`/`VALIDATE`, whether `vmax`/`x_front` vary in time, any NaN.

---

## 5. Paste-back template

```text
compile: cpu_ok? gpu_ok?
B4 cpu t64 r01/r02/r03 wall=  /  /   VALIDATE=
B4 scan t=1/8/16/32/64 wall=
B2 L1/L2/L3 gpu smoke: EXIT/VALIDATE / xmax moving?
```

## Do not

- Do not delete old `B4_L4_cpu_fp32_benchmark_r0*` (keep as 128-default reference)
- Do not start C1 ×3 / B2 formal ×3 (wait for smoke pass)