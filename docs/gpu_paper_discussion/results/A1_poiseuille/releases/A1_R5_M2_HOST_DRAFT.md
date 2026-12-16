# A1 mixed Poiseuille — R5 M2 host physics draft

Date: 2026-11-18  
Status: **Host physics matrix (GPU FP32 + CPU FP32 t64, L1–L3) passed**; CPU FP64 not re-run in this revision

## Configuration

| Item | Value |
|---|---|
| T_end | 4 s |
| Profile | **101** points (`GPU_PAPER_PROFILE_POINTS`) |
| Pressure drop | Prescribed BC and interior measured **reported separately** |
| Mass | Inject/delete particle accounting (ρ₀·dp²) |
| VTP | L2 GPU validate only (runner convention) |
| Acceptance | 101-point steady-state gate + `post_validate_run` |

Legacy 15-point `*_validate_r01` runs **not** cleared for this revision.

## Results (all EXIT:0 / VALIDATE:PASS / 101/101 Passed)

| run_id | wall_s | L2/Uf | Linf/Uf | \|Q−Qa\|/Qa @≈4 | Δp_meas |
|---|---:|---:|---:|---:|---:|
| `A1_L1_gpu_fp32_validate_m2lead01` | 5.04 | 0.00247 | 0.00401 | 0.059 | 0.078 |
| `A1_L1_cpu_fp32_validate_t64_m2lead01` | 4.86 | 0.00662 | 0.00909 | 0.064 | 0.066 |
| `A1_L2_gpu_fp32_validate_m2r01` | 10.63 | 0.00485 | 0.00651 | 0.021 | 0.088 |
| `A1_L2_cpu_fp32_validate_t64_m2r01` | 14.55 | 0.00509 | 0.00636 | 0.021 | 0.088 |
| `A1_L3_gpu_fp32_validate_m2r01` | 24.17 | 0.00306 | 0.00411 | 0.008 | 0.090 |
| `A1_L3_cpu_fp32_validate_t64_m2r01` | 58.62 | 0.00421 | 0.00625 | 0.010 | 0.090 |

Prescribed Δp = 0.1 Pa (constant throughout). Report Q and profile errors separately; Q closure improves clearly with refinement.

## Remaining items

- Task-sheet CPU **FP64** at three levels: optional follow-up runs (`cpu_fp64` + existing `build_cpu_fp64`)  
- Profile post-processing plots at 3 s / 4 s optional; field VTP L2 GPU only  