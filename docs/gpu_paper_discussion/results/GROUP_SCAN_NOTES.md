# B2 + B4 L3 group scan

Last updated: 2026-11-08 (**24/24 ok**)

## Purpose
Fix L3, vary only SYCL `work_group_size` ∈ {32,64,128,256}×3, check whether main-table default G=64 is reasonable.  
**B3 excluded** (fine levels unstable; paper may use B4 instead).

## Results summary (median wall_solver)

| G | B2 L3 | B4 L3 | vs G=64 |
|---|---|---|---|
| 32 | 10.09 s | 4.09 s | ~5–7% slower |
| **64** | **9.58 s** | **3.81 s** | baseline |
| 128 | 9.16 s | 3.79 s | B2 ~4% faster; B4 ≈flat |
| 256 | 8.50 s | 3.66 s | fastest (B2 −11%; B4 −4%) |

Good repeatability (spread mostly ≤2%). Main table can still use **G=64**; note G=256 slightly better but not default.  
(Early mistaken `g1007` runs incident log only, not in main table.)

## Implementation (no `src/` change)
| File | Role |
|---|---|
| `extra_src/shared/gpu_paper/gpu_paper_sycl_group.h` | read `GPU_PAPER_GROUP`, `setWorkGroupSize` |
| `run_b2.sh` / `run_b4.sh` | optional env; RUN_ID includes `_g${GROUP}` |
| `run_group_scan_b2_b4.sh` | batch scan |

## How to run

```bash
# Rebuild GPU B2/B4 first (register safety cap)
cd /home/yongchuan/SPHinXsys-gpu-paper/build && ninja test_3d_gpu_paper_b2_dambreak test_3d_gpu_paper_b4_passive_cantilever

# Clear bad residue (if GPU_PAPER_GROUP=1007 was exported)
unset GPU_PAPER_GROUP GROUPS

tmux new -s groupscan
bash /home/yongchuan/SPHinXsys-gpu-paper/docs/gpu_paper_discussion/scripts/run_group_scan_b2_b4.sh
```

Single-point example:

```bash
env -u GPU_PAPER_GROUP CUDA_VISIBLE_DEVICES=1 GPU_PAPER_GROUP=128 RUN_SUFFIX=r01 \
  bash .../scripts/run_b2.sh L3 gpu_fp32 benchmark
```

G=64 points can compare to existing `B*_L3_gpu_fp32_benchmark_r0*` (without `_g64`); scan runs write `*_benchmark_g64_r0*`.

## Incident log (2026-11-08)
Parent shell retained **`GPU_PAPER_GROUP=1007`** (or old script misused `GROUPS`) → B2 g1007 three runs “accidentally” ok, B4 L3 register limit (80×1007 > 65536) `EXIT:134`.  
Fixed: scan uses `SCAN_GROUPS`; `gpu_paper_sycl_group.h` hard cap **512**.