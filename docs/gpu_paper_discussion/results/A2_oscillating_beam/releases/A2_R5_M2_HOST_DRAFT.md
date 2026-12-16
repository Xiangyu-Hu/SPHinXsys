# A2 oscillating beam — R5 M2 host physics draft

Date: 2026-11-18  
Status: **Host physics matrix (GPU FP32 + CPU FP32 t64, L1–L3) passed**

## Configuration

| Item | Value |
|---|---|
| T_end | 2 s |
| Resolution | L1 PH/dp=10, L2=20, L3=40 |
| Diagnostics | Tip displacement/velocity, kinetic energy, **SVK strain energy** (from `DeformationGradient`) |
| Post-processing | `postprocess_a2_tip_metrics.py`: window amplitude/period 0.8–1.9 + stride 1/2/4 sensitivity |
| VTP | L2 GPU validate only |
| Acceptance | EXIT:0 + VALIDATE:PASS; finite strain energy; downsampled amplitude change ≤ ~2% (stride4) |

Legacy `*_validate_r01/r02` **not** cleared for this revision. ENOG reference table comparison remains external manual work (no fabricated errors).

## Results

| run_id | wall_s | tip± | window amp | period s | Δamp stride2/4 |
|---|---:|---|---:|---:|---|
| `A2_L1_gpu_fp32_validate_m2lead01` | 23.37 | ±0.113 | 0.1126 | 0.278 | −0.5% / −1.8% |
| `A2_L1_cpu_fp32_validate_t64_m2lead01` | 15.62 | ±0.113 | 0.1126 | 0.278 | −0.5% / −1.8% |
| `A2_L2_gpu_fp32_validate_m2r01` | 27.45 | ±0.110 | 0.1102 | 0.267 | −0.5% / −1.8% |
| `A2_L2_cpu_fp32_validate_t64_m2r01` | 49.41 | ±0.110 | 0.1102 | 0.267 | −0.5% / −1.8% |
| `A2_L3_gpu_fp32_validate_m2r01` | 57.58 | ±0.110 | 0.1092 | 0.265 | −0.4% / −1.7% |
| `A2_L3_cpu_fp32_validate_t64_m2r01` | 189.98 | ±0.110 | 0.1092 | 0.265 | −0.4% / −1.7% |

GPU↔CPU tip/amplitude/period match per level; strain energy finite throughout (peak ≈4.04–4.05).

## Remaining items

- Optional CPU FP64 at three levels  
- ENOG §4.1 digitized table comparison (external)  
- Next case: **A3**  