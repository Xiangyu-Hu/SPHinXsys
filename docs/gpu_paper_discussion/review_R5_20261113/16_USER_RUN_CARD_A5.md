# User run card #16 — A5 FSI2 M2 (foreground short runs)

Official baseline: **shared Reload**, **do not** use `GPU_PAPER_ALIGN=1`.

```bash
source /opt/intel/oneapi/setvars.sh --force
export CUDA_VISIBLE_DEVICES=1
ROOT=/home/yongchuan/SPHinXsys-gpu-paper
DISC=$ROOT/docs/gpu_paper_discussion
```

## 1. Build (TBB / sycl_group just added)

```bash
ninja -C $ROOT/build_gpu_fp32_r5 test_2d_gpu_paper_a5_fsi2
ninja -C $ROOT/build_cpu_fp32_r5 test_2d_gpu_paper_a5_fsi2
```

## 2. L1 — **passed** (2026-11-18)

Shared Reload sha consistent; smoke + lead `VALIDATE:PASS`; tip motion present. See `15_M2_A5_PROGRESS.md`.

## 3. L2 — **passed** (2026-11-18)

GPU 85 s / CPU 120 s; `VALIDATE:PASS`; 175–200 half-amplitude ≈0.80/0.78.

## 4. L3 — **passed** (2026-11-18)

GPU 187 s / CPU 472 s; half-amplitude ≈0.910/0.907. Draft: `A5_R5_M2_HOST_DRAFT.md`. **A1–A5 M2 host physics complete.**