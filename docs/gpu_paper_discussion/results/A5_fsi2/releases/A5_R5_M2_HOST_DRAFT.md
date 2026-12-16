# A5 FSI2 — R5 M2 host physics draft

Date: 2026-11-18  
Status: **Host physics matrix (GPU FP32 + CPU FP32 t64, L1–L3) passed**

## Configuration

| Item | Value |
|---|---|
| End time | End_Time=200; acceptance window **175–200** |
| Resolution | L1 D/dp=10, L2=20, L3=40 |
| Initial state | Per level: GPU relax → `shared_reload/<L>/Reload.xml`; both ends `GPU_PAPER_SHARED_RELOAD=1` |
| Boundary | emitter/disposer (not classic periodic+sponge) |
| Official baseline | **Do not** use `ALIGN=1` (fixed dt / sort-off for diagnostics only) |
| VTP | L2 GPU only (archived) |
| Acceptance | EXIT:0 + VALIDATE:PASS; tip motion; `tip_reject=0`; Reload sha match across ends |

Legacy `*_share01` / `*_ck*` / `*_align*` **not** cleared for this revision.

## Results (tip_disp_y half-amplitude)

| run_id | wall_s | full-window half-amp | 175–200 half-amp |
|---|---:|---:|---:|
| `A5_L1_gpu_fp32_validate_m2lead01` | 42.0 | 0.344 | 0.344 |
| `A5_L1_cpu_fp32_validate_t64_m2lead01` | 39.3 | 0.310 | 0.242 |
| `A5_L2_gpu_fp32_validate_m2r01` | 85.1 | 0.809 | 0.802 |
| `A5_L2_cpu_fp32_validate_t64_m2r01` | 120.2 | 0.784 | 0.784 |
| `A5_L3_gpu_fp32_validate_m2r01` | 187.3 | 0.910 | 0.910 |
| `A5_L3_cpu_fp32_validate_t64_m2r01` | 471.8 | 0.907 | 0.907 |

Amplitude rises with refinement (L1→L2→L3), recorded quantitatively; no “chaos” exemption. L3 GPU↔CPU half-amplitude nearly identical; L1 window shows larger CPU phase/amplitude bias (expected without ALIGN). Boundary-setup effects noted in prose.

## Shared Reload (this revision)

| Level | sha256 prefix |
|---|---|
| L1 | `82513a44…daf7f147` |
| L2 | `475196de…735cbb76` |
| L3 | `295f1ae1…c9c32d6b` |

## Remaining items

- Optional CPU FP64; optional ALIGN diagnostic comparison (not in official baseline)  
- Literature amplitude/frequency/phase tables compared externally  
- **A1–A5 M2 host physics matrix complete**