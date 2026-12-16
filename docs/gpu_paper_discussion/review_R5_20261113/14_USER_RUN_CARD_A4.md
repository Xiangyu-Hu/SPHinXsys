# User run card #14 — A4 two-phase dam break M2 (foreground short runs)

```bash
source /opt/intel/oneapi/setvars.sh --force
export CUDA_VISIBLE_DEVICES=1
ROOT=/home/yongchuan/SPHinXsys-gpu-paper
DISC=$ROOT/docs/gpu_paper_discussion
```

## 1. Build (TBB / sycl_group just added)

```bash
ninja -C $ROOT/build_gpu_fp32_r5 test_2d_gpu_paper_a4_two_phase_dambreak
ninja -C $ROOT/build_cpu_fp32_r5 test_2d_gpu_paper_a4_two_phase_dambreak
```

## 2. L1 smoke + lead — **passed** (2026-11-18)

Four runs `EXIT:0` / `VALIDATE:PASS`; `x_front`/`vmax` not frozen. See `13_M2_A4_PROGRESS.md`.

## 3. L2/L3 — partially complete

L2 both ends + L3 GPU **PASS**. L3 CPU t64 `m2r01` **EXIT:139** (failed sample retained).

## 4. L3 CPU `m2r02` — **passed** (2026-11-18)

Official point wall≈71.2 s; `m2r01` failure sample retained. Draft: `A4_R5_M2_HOST_DRAFT.md`. Next case: card #16 **A5**.