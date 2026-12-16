# User run card #12 — A3 D4 M2 (foreground short runs)

```bash
source /opt/intel/oneapi/setvars.sh --force
export CUDA_VISIBLE_DEVICES=1
ROOT=/home/yongchuan/SPHinXsys-gpu-paper
DISC=$ROOT/docs/gpu_paper_discussion
```

## 1. Build

```bash
ninja -C $ROOT/build_gpu_fp32_r5 test_2d_gpu_paper_a3_windows_frame_D4
ninja -C $ROOT/build_cpu_fp32_r5 test_2d_gpu_paper_a3_windows_frame_D4
```

## 2. L1 smoke + lead — **passed** (2026-11-18)

Four runs `EXIT:0` / `VALIDATE:PASS`; `heat_flux_nonzero=true`; GPU↔CPU heat flux match. See `11_M2_A3_PROGRESS.md`.

## 3. L2 — **passed** (2026-11-18)

GPU 11.7 s / CPU t64 54.4 s; `VALIDATE:PASS`; heat flux match; VTP archived.

## 4. L3 — **passed** (2026-11-18)

GPU 84.4 s / CPU t64 821 s; `VALIDATE:PASS`; heat flux match. Draft: `results/A3_windows_frame_D4/releases/A3_R5_M2_HOST_DRAFT.md`. Next case: card #14 **A4**.