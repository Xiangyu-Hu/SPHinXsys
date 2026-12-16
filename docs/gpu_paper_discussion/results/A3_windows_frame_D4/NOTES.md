# A3 window-frame heat transfer D4 — run log

Last updated: 2026-11-18 (R5 M2: L1–L3 `m2*` PASS; see `A3_R5_M2_HOST_DRAFT.md`)

## R5 M2 status

- E02 nonzero heat flux shown in `m1heat01`; CK matrix `*_ck01` is legacy revision control.  
- **L1–L3 `m2*`**: GPU+CPU t64 all PASS; heat flux match; L2 VTP archived.  
- This round re-runs use `m2*`; pseudo-time 0.02 **is not** physical seconds.  
- COMSOL L2D/Uf still post-processing. Draft: `releases/A3_R5_M2_HOST_DRAFT.md`. Next case: **A4**.

### `m2lead01` L1 heat-flux summary

| run | wall_s | heat_int | heat_ext | residual | Φ min/max |
|---|---:|---:|---:|---:|---|
| GPU | 2.76 | 535.883 | −534.915 | 0.968 | 1.73 / 18.57 |
| CPU t64 | 5.64 | 535.883 | −534.915 | 0.968 | 1.73 / 18.57 |

### `m2r01` L2 heat-flux summary

| run | wall_s | heat_int | heat_ext | residual | Φ min/max |
|---|---:|---:|---:|---:|---|
| GPU | 11.74 | 530.215 | −529.311 | 0.903 | 1.79 / 18.56 |
| CPU t64 | 54.42 | 530.215 | −529.311 | 0.904 | 1.79 / 18.56 |

### `m2r01` L3 heat-flux summary

| run | wall_s | heat_int | heat_ext | residual | Φ min/max | tend |
|---|---:|---:|---:|---:|---|---:|
| GPU | 84.44 | 528.413 | −526.334 | 2.078 | 1.82 / 18.54 | 0.022 |
| CPU t64 | 821.17 | 528.413 | −526.334 | 2.078 | 1.82 / 18.54 | 0.022 |

## Conventions (Duration V2)

| Item | Value |
|---|---|
| Variant | **D4** (D7 alternate; not on this branch yet) |
| End time | **Pseudo-time End_Time=0.02** (not physical seconds); try 0.04/0.08 if not converged |
| Schedule | `schedules/A3_validate_T0p02_bound.json` (0–0.02×100; VTP 0.004/0.008/0.012/0.016/0.02) |
| Resolution | `GPU_PAPER_DH_OVER_DP` = **scale**: L1=1→dp=1mm, L2=2→0.5mm, L3=4→0.25mm |
| VTP | GPU L2 only |
| API | **Classic SPH** (not CK); repo has no ready-made SYCL D4. Whether GPU build passes is determined on site |
| Binary | `test_2d_gpu_paper_a3_windows_frame_D4` |

## Official validate matrix

| run_id | Status | wall_s | Notes |
|---|---|---:|---|
| `A3_D4_L1_gpu_fp32_validate_r01` | **ok** EXIT:0 | 2.94 | scale=1; pseudo-time→0.02 |
| `A3_D4_L1_cpu_fp32_validate_r01` | **ok** EXIT:0 | 2.97 | L1 CPU control |
| `A3_D4_L1_cpu_fp64_validate_r01` | **ok** EXIT:0 | 3.56 | L1 CPU control |
| `A3_D4_L2_gpu_fp32_validate_r01` | **ok** EXIT:0 | 26.31 | scale=2; VTP=1; fields `runs/.../vtp/` |
| `A3_D4_L2_cpu_fp32_validate_r01` | **ok** EXIT:0 | 26.42 | L2 CPU control |
| `A3_D4_L2_cpu_fp64_validate_r01` | **ok** EXIT:0 | 41.07 | L2 CPU control |
| `A3_D4_L3_gpu_fp32_validate_r01` | **ok** EXIT:0 | 1191.4 | scale=4; pseudo-time slightly past 0.02 (~0.022, block-integration overshoot) |
| `A3_D4_L3_cpu_fp32_validate_r01` | **ok** EXIT:0 | 1168.8 | L3 CPU control |
| `A3_D4_L3_cpu_fp64_validate_r01` | **ok** EXIT:0 | 1984.5 | L3 CPU control; end time≈0.0200 |

## Status

**A3 D4 official L1–L3 × GPU/CPU FP32/CPU FP64 validate complete.** On classic SPH path GPU≈CPU32 wall time (GPU not fully utilized). COMSOL/L2D/Uf still `not_collected`. Next case: A4.

## SYCL (2026-11-05)
Switched to **DiffusionRelaxationCK + Robin CK**; GPU build passed. See `NOTES_SYCL.md`.

## CK alignment re-runs (2026-11-06)

| run_id | EXIT | wall_solver (s) | backend |
|---|---:|---:|---|
| A3_D4_L1_gpu_fp32_validate_ck01 | 0 | ≈2.88 | sycl_ck_gpu |
| A3_D4_L1_cpu_fp32_validate_ck01 | 0 | ≈5.41 | cpu_ck |
| A3_D4_L1_cpu_fp64_validate_ck01 | 0 | ≈5.93 | cpu_ck |

L1 three backends `status=ok`, api `DiffusionRelaxationCK_Robin_LocalIsotropicDiffusion`; GPU/CPU32 probes nearly match, CPU64 diff ~1e-3–2e-2 °C (pseudo-time 0.02 transient).

| run_id | EXIT | wall_solver (s) |
|---|---:|---:|
| A3_D4_L2_gpu/c32/c64_validate_ck01 | 0 | ≈11.5 / 49.8 / 59.2 |
| A3_D4_L3_gpu/c32/c64_validate_ck01 | 0 | ≈83.9 / 719 / 813 |

L2–L3 all `ok`; GPU↔CPU32 probes match (or within machine precision), small diff vs CPU64. **A3 CK accuracy matrix L1–L3 × three backends complete.**