# A4 two-phase dambreak — R5 M2 host physics draft

Date: 2026-11-18  
Status: **Host physics matrix (GPU FP32 + CPU FP32 t64, L1–L3) passed**  
Official L3 CPU point: `m2r02` (`m2r01` EXIT:139 kept as failure sample)

## Configuration

| Item | Value |
|---|---|
| End time | End_Time=10 (tau=10, H=g=1) |
| Resolution | L1 LH/dp=20, L2=40, L3=80 |
| Diagnostics | x_front / h1/h2 / pressure / phase masses / energy / vmax / rho_dev |
| VTP | L2 GPU only (archived `.../m2r01/vtp/`) |
| Acceptance | EXIT:0 + VALIDATE:PASS; wave front/vmax **not frozen**; water mass conserved |
| Geometry | **Current source** DL=5.3H DH=2H probe y=0.2H — **not** literature 5.366H/2.5H/0.19H |

Legacy `*_validate_r01` **not** cleared for this revision. Literature quantitative error reported only after a frozen geometry-matched configuration.

## Results

| run_id | wall_s | x_front end | x_front max | Notes |
|---|---:|---:|---:|---|
| `A4_L1_gpu_fp32_validate_m2lead01` | 4.36 | 5.283 | 5.288 | |
| `A4_L1_cpu_fp32_validate_t64_m2lead01` | 5.21 | 5.279 | 5.289 | |
| `A4_L2_gpu_fp32_validate_m2r01` | 11.51 | 5.294 | 5.295 | VTP archived |
| `A4_L2_cpu_fp32_validate_t64_m2r01` | 16.94 | 5.294 | 5.297 | |
| `A4_L3_gpu_fp32_validate_m2r01` | 27.87 | 5.296 | 5.297 | |
| `A4_L3_cpu_fp32_validate_t64_m2r02` | 71.19 | 5.296 | 5.300 | Official point |
| `A4_L3_cpu_fp32_validate_t64_m2r01` | — | — | — | **FAIL EXIT:139** @t≈9.97; kept |

GPU↔CPU wave front matches per level; water mass conserved throughout. Post-impact tip/vmax endpoints may differ across backends; do not use instantaneous vmax at the final step as a hard gate.

## Remaining items

- Optional CPU FP64  
- Literature geometry-matched configuration (freeze separately)  
- L3 CPU occasional SIGSEGV: failure sample + successful retry on record  
- Next case: **A5**