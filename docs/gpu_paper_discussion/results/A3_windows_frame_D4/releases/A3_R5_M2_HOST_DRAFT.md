# A3 windows-frame D4 — R5 M2 host physics draft

Date: 2026-11-18  
Status: **Host physics matrix (GPU FP32 + CPU FP32 t64, L1–L3) passed**

## Configuration

| Item | Value |
|---|---|
| End time | **Pseudo-time End_Time=0.02** (not physical seconds) |
| Resolution | L1 scale=1, L2=2, L3=4 (dp=1/0.5/0.25 mm) |
| Diagnostics | Inner/outer heat flux Average-proxy, heat-balance residual, Φ range, temperature change L2/Linf |
| Post-processing | `postprocess_a3_heat_metrics.py` |
| VTP | L2 GPU validate only (archived `.../m2r01/vtp/`) |
| Acceptance | EXIT:0 + VALIDATE:PASS; `heat_flux_nonzero=true`; GPU↔CPU heat flux match |

Legacy `*_r01` / `*_ck01` **not** cleared for this revision. COMSOL L2D/Uf still `not_collected` (no tables, no invented values).

## Results

| run_id | wall_s | heat_int | heat_ext | residual | Φ min/max | tend |
|---|---:|---:|---:|---:|---|---:|
| `A3_D4_L1_gpu_fp32_validate_m2lead01` | 2.76 | 535.883 | −534.915 | 0.968 | 1.73 / 18.57 | 0.0201 |
| `A3_D4_L1_cpu_fp32_validate_t64_m2lead01` | 5.64 | 535.883 | −534.915 | 0.968 | 1.73 / 18.57 | 0.0201 |
| `A3_D4_L2_gpu_fp32_validate_m2r01` | 11.74 | 530.215 | −529.311 | 0.903 | 1.79 / 18.56 | 0.0200 |
| `A3_D4_L2_cpu_fp32_validate_t64_m2r01` | 54.42 | 530.215 | −529.311 | 0.904 | 1.79 / 18.56 | 0.0200 |
| `A3_D4_L3_gpu_fp32_validate_m2r01` | 84.44 | 528.413 | −526.334 | 2.078 | 1.82 / 18.54 | 0.0220 |
| `A3_D4_L3_cpu_fp32_validate_t64_m2r01` | 821.17 | 528.413 | −526.334 | 2.078 | 1.82 / 18.54 | 0.0220 |

GPU↔CPU heat flux / Φ match per level. L3 end time ~0.022 is block-integration overshoot (historical too; not attributed to floating-point tail error). L3 `temp_change_*_last=0` (near steady at end of pseudo-time).

## Remaining items

- Optional CPU FP64 at three levels  
- COMSOL L2D/Uf external post-processing  
- If gates require stricter pseudo-time alignment: try 0.04/0.08 on same trajectory (current 0.02 heat-flux gate already passed)  
- Next case: **A4**