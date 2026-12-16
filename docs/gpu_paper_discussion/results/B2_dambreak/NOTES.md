# B2 3D dambreak — run log

Last updated: 2026-11-18 (R5: see `releases/B2_R5_HOST_DRAFT.md`)

## R5 host conclusion (2026-11-18)

- GPU **L3** ×3 official points PASS (median wall≈9.60 s) → COMMON  
- CPU/GPU **L2** ×3 same-level control PASS (CPU≈4.73 s / GPU≈3.04 s ≈1.56×)  
- CPU **L3** FP32 two validate runs non-finite failure this revision → **not official**  
- Details: `releases/B2_R5_HOST_DRAFT.md`  


## Conventions (Duration V2)

| Item | Value |
|---|---|
| End time | **End_Time=10** (H=g=1 → tau=t) |
| Geometry | CPC appendix match: DL=5.366, DH=2, DW=0.5; water column 2×1×0.5; probes incl. (DL,0.2,0.5 DW) |
| Resolution | `GPU_PAPER_DH_OVER_DP`=**LH/dp**: L1=10→0.1, L2=20→0.05, L3=40, L4=80, L5=160 |
| benchmark | `B2_benchmark_T10_bound.json` (0–10 step 0.2, 51 points); **VTP off**; official ×3 |
| validate/showcase | `B2_validate_T10_bound.json` (100+impact refinement); VTP **showcase GPU only** |
| Binary | `test_3d_gpu_paper_b2_dambreak` |

## Official matrix (pending runs)

| run_id | Status | wall_s | Notes |
|---|---|---:|---|
| `B2_L2_gpu_fp32_smoke_r01` | **ok** EXIT:0 | 0.07 solver / 0.34 process | T=0.2; end≈0.202; N_active=8000 |
| build gpu/cpu32/cpu64 | **ok** EXIT:0 | — | All three binaries ready |
| `B2_L3_gpu_fp32_benchmark_r01` | **ok** EXIT:0 | **11.85** | LH/dp=40; end≈9.62→10; lead acceptable |

## Status

GPU L1–L5 / CPU L1–L3 first round ok. L4 CPU had `timestep_collapse`/hang (energy NaN).  
**2026-11-05**: L4 CPU `r02` (added water-phase BoundingFromWallCK) **EXIT:139 segfault** at t≈4.80.  
GPU L4 `r01` success used **pre-patch** binary; not directly comparable.  
Removed single-phase wall bounding (§2.7 for light phase); kept dt/NaN/substep abort. L4/L5 CPU marked high-resolution unstable; prioritize GPU five levels + CPU≤L3.

**2026-11-08 CPU L3 ×3**: `r01/r02` ok (T→10); `r03/r04` failed `mech_e=nan` → `non_finite_state` at t≈8.6–9.2. FP32 dambreak occasional instability, **no further retries**; report performance median from r01/r02 with ×2 note only. GPU L3 ×3 still all ok.

| `B2_L5_cpu_fp32_benchmark_r01` | **killed** EXIT:137 | — | 2026-11-05 06:30 UTC user abort; switched to B3 |