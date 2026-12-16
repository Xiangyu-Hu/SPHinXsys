# B3 twisting column — R5 limited diagnostic draft

Date: 2026-11-18  
Status: **Limited diagnostic complete** (not external COMMON; not primary solid performance candidate)

## Minimal set `m2diag01`

| run_id | status | wall_s | tend | Notes |
|---|---|---:|---:|---|
| `B3_L2_gpu_fp32_smoke_m2diag01` | ok | 0.08 | 0.050 | PASS |
| `B3_L2_cpu_fp32_smoke_t64_m2diag01` | ok | 0.14 | 0.050 | PASS |
| `B3_L2_gpu_fp32_benchmark_m2diag01` | ok | 0.63 | 0.500 | PASS |
| `B3_L2_cpu_fp32_benchmark_t64_m2diag01` | ok | 1.26 | 0.500 | PASS |
| `B3_L3_gpu_fp32_benchmark_m2diag01` | **timestep_collapse** | 0.51 | ≈0.099 | bad acoustic_dt@N≈1532; kept |
| `B3_L3_cpu_fp32_benchmark_t64_m2diag01` | **timestep_collapse** | 3.07 | nan | acoustic_dt=nan@N≈1506; kept |
| `B3_L3_cpu_fp64_benchmark_m2diag01` | ok | 17.97 | 0.500 | PASS |

Consistent with historical matrix: usable neighbor level L2 stable; earliest instability L3 only full run in FP64; FP32 collapses on both ends. **L4/L5 not run.**

## Conclusion

- B3 **not** in this round’s external benchmark; use **B4** for solid performance main table.  
- See `review_R5_20261113/20_M5_RELEASE_INDEX_AND_B4_VS_B3.md`.