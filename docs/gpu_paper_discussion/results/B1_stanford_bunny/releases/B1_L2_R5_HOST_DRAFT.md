# B1 Stanford bunny relaxation — R5 host draft release

Date: 2026-11-18  
Status: **Host draft ready for external benchmark pre-build** (L2 I=1000)

## Configuration summary

| Item | Value |
|---|---|
| case | B1 unmodified STL solid → LevelSet → Lattice → relax |
| Resolution | L2: `L_char/dp=160`, N≈806345 |
| Iterations | I=1000 (benchmark) |
| precision | FP32 |
| VTP | off (official) |
| GPU | CUDA_VISIBLE_DEVICES=1 |
| CPU | `GPU_PAPER_NUM_THREADS=64` (TBB) |
| Acceptance | `post_validate_run.sh`; identity / EXPECT_BACKEND |

## Accepted official runs

### GPU L2 ×3

| run_id | wall_process_s | wall_solver_s (relax) | residual@1000 |
|---|---:|---:|---:|
| `B1_L2_gpu_fp32_benchmark_r01` | 8.936 | 5.586 | 5.35e-6 |
| `B1_L2_gpu_fp32_benchmark_r02` | 8.882 | 5.584 | 5.31e-6 |
| `B1_L2_gpu_fp32_benchmark_r03` | 8.929 | 5.617 | 5.72e-6 |

Median wall ≈ **8.93 s** (spread ≈0.6%); median solver ≈ **5.59 s**.

### CPU L2 t64 ×3

| run_id | wall_process_s | wall_solver_s | residual@1000 | tbb |
|---|---:|---:|---:|---:|
| `B1_L2_cpu_fp32_benchmark_t64_r01` | 52.186 | 48.581 | 6.08e-6 | 64 |
| `B1_L2_cpu_fp32_benchmark_t64_r02` | 53.913 | 50.173 | 5.95e-6 | 64 |
| `B1_L2_cpu_fp32_benchmark_t64_r03` | 54.318 | 50.638 | 5.49e-6 | 64 |

Median wall ≈ **53.91 s** (spread ≈4.0%); median solver ≈ **50.17 s**.

### Same-level speedup

| Metric | CPU/GPU |
|---|---:|
| wall_process median | ≈ **6.04×** |
| wall_solver (relax_loop) median | ≈ **8.98×** |

Lead `m3lead01` (validate) same order of magnitude as official points.

## External benchmark

- `ready_for_external_benchmark` (GPU L2): **true**
- CPU control: same-level L2 t64; do not use legacy unpinned-thread `B1_L2_cpu_fp32_benchmark_r0*` as this revision baseline

## Explicitly excluded

- L4/L5 not official points this revision (historical segfault/OOM)  
- Legacy registry L1–L3 points lack gates; do not promote directly to this revision COMMON  