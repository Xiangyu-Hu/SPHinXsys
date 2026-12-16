# R5 host COMMON status (2026-11-18)

## Frozen / external-card ready

| case | COMMON | CPU comparison | release |
|---|---|---|---|
| **B4** | L4 GPU ×3 (median≈62.5 s); CPU t64 ×3 (median≈466 s) ≈7.45× | Thread sweep 1/8/16/32/64 ×1 each done | `results/B4_passive_cantilever/releases/B4_L4_R5_HOST_DRAFT.md` |
| **B2** | L3 GPU ×3 (median≈9.60 s) | L2 CPU/GPU ×3 same tier (≈1.56×); L3 CPU not an official point | `results/B2_dambreak/releases/B2_R5_HOST_DRAFT.md` |
| **B1** | L2 GPU ×3 (median wall≈8.93 s) | L2 CPU t64 ×3 (median≈53.91 s) ≈6.04× wall / ≈8.98× solver | `results/B1_stanford_bunny/releases/B1_L2_R5_HOST_DRAFT.md` |

## Gates

- `validate_run_outputs.py` + `post_validate_run.sh` wired into each `run_*.sh`  
- `GPU_PAPER_NUM_THREADS` / `GPU_PAPER_EXPECT_BACKEND` / C1 CMake identity gate in place  

## External formal bundle (published)

- Directory: `docs/gpu_paper_discussion/releases/R5_COMMON_B4B2B1_2026-11-18/`  
- Archive: `docs/gpu_paper_discussion/releases/R5_COMMON_B4B2B1_2026-11-18.zip` (~3.4 MB)  
- `ready_for_external_benchmark`: B4/B2/B1 = **true**; includes `commands.md`, overlay, schedules, STL, validate, checksums  
- External order: **B4 → B2 → B1** (GPU×3); C1 not included  

## A-group M2 (host physics)

| case | Status | draft |
|---|---|---|
| A1–A5 | **L1–L3 × GPU+CPU t64 PASS** | each `*_R5_M2_HOST_DRAFT.md` |

## Next steps

1. External machines pick up zip, follow `commands.md`, return results  
2. Host: **B3 quota diagnostic `m2diag01` done** (L2 ok / L3 FP32 collapse / L3 CPU64 ok); B4 replaces B3  
3. M5 index: `20_M5_RELEASE_INDEX_AND_B4_VS_B3.md`; **C1 formal ×3 still forbidden**; wait for external returns  