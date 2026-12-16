# B3 3D twisting column — run log

Last updated: 2026-11-18 (R5: limited diagnostic entry added; see `review_R5_20261113/18_M3_B3_LIMITED_DIAG.md`)

## R5 limited diagnostic

- **No** L4/L5 long runs / ×3. Minimal set: L2 usable neighbor level + L3 earliest instability + L3 CPU64.  
- **`m2diag01` complete**: L2 PASS; L3 FP32 collapse (kept); L3 CPU64 PASS.  
- Draft: `releases/B3_R5_LIMITED_DIAG_DRAFT.md`. B4 replacement: `20_M5_RELEASE_INDEX_AND_B4_VS_B3.md`.

## Conventions (Duration V2)

| Item | Value |
|---|---|
| End time | **End_Time=0.5 s** |
| Material | Source: ρ=1100, E=17e6, **ν=0.45**, ω0=-300 (differs from ENOG ν=0.49, must declare) |
| Resolution | `GPU_PAPER_DH_OVER_DP`=**PH/dp**: L1=5, L2=10 (source), L3=20, L4=40, L5=80 |
| benchmark | `B3_benchmark_T0p5_bound.json` (0–0.5 step 0.01, 51 points); VTP off; official ×3 TBD |
| validate/showcase | `B3_validate_T0p5_bound.json` (100 points); VTP showcase GPU only |
| Probes | End center (PL,0,0) + off-axis (PL,0.35,0); cross-section angle fit still missing |
| Binary | `test_3d_gpu_paper_b3_twisting_column` |

## Official matrix (benchmark r01)

|  | GPU FP32 | CPU FP32 | CPU FP64 |
|---|---|---|---|
| L1 | **ok** | **ok** | **ok** |
| L2 | **ok** | **ok** | **ok** |
| L3 | fail collapse | fail collapse | **ok** |
| L4 | fail collapse | fail collapse | fail collapse |
| L5 | fail collapse | fail collapse | fail collapse |

### This round extra runs (L4/L5 CPU)

| run_id | Status | wall_s | collapse ~t |
|---|---|---:|---|
| `B3_L4_cpu_fp32_benchmark_r01` | timestep_collapse | 46.5 | ~0.08–0.09 (`acoustic_dt=nan`) |
| `B3_L4_cpu_fp64_benchmark_r01` | timestep_collapse | 85.9 | ~0.084 (`-nan`) |
| `B3_L5_cpu_fp32_benchmark_r01` | timestep_collapse | 405 | ~0.048 (`nan`) |
| `B3_L5_cpu_fp64_benchmark_r01` | timestep_collapse | 1270 | ~0.047 (`acoustic_dt→0`) |

Note: L4/L5 collapse even on **CPU64**, so fine-level issue is not FP32 rounding alone; only L3 CPU64 completes 0.5 s.

## Status

**15/15 matrix cells have r01 records.**  
Usable performance/correctness main table: **L1–L2 three backends + L3 CPU64**; L3 FP32 and L4–L5 all ends marked **blocked (timestep_collapse)**. ×3 and damping/CFL investigation TBD.