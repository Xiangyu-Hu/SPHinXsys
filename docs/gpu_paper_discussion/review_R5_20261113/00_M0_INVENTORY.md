# R5 M0 Inventory (4090 host)

Date: 2026-11-14  
Branch: `paper/gpu-data-acceptance-r5-20261113` (from `paper/sycl-gpu-benchmarks@d39f55b21`)

## Repository identity

| Repo | Path | Branch | HEAD |
|---|---|---|---|
| SPHinXsys (paper) | `/home/yongchuan/SPHinXsys-gpu-paper` | `paper/gpu-data-acceptance-r5-20261113` | based on `d39f55b21` |
| EinSIMO (C1) | `/home/yongchuan/SPHinXsys-EinSIMO-gearbox-paper` | `yongchuan/reducer` | `7a7c4e163` |

No overwrite/deletion of historical runs; no `reset --hard` / `git clean -fd`.

## Build identity (C1 critical, E04)

EinSIMO current `build/CMakeCache.txt`:

- `SPHINXSYS_USE_SYCL=ON`
- `SPHINXSYS_SYCL_TARGETS=nvptx64-nvidia-cuda`

Therefore `test_3d_gearbox_real_cpu` is **not** a native TBB host baseline; the full run recorded as `C1_case8_cpu_fp32_...` shows:

- `backend=cuda`, `device_name=NVIDIA GeForce RTX 4090`
- `wall_solver_s≈26048.8` (same order of magnitude as GPU×3 median≈26477)

**Conclusion: this “CPU” run is invalid and must not enter CPU speedup ratios.**  
Next (M1/M4): separate `build_cpu_fp32_r5` (SYCL off) and `build_gpu_fp32_r5`; exit on failed identity check at startup.

## Historical audit outputs

Tool: `docs/gpu_paper_discussion/scripts/audit_existing_runs.py`  
Directory: `docs/gpu_paper_discussion/review_R5_20261113/`

| File | Meaning |
|---|---|
| `historical_run_audit.csv` | Full 239 entries |
| `invalid_runs.csv` | 41 invalid/suspect |
| `missing_run_assets.csv` | Missing summary/log/EXIT |
| `run_registry.csv` / `accepted_run_registry.csv` | Registry and provisionally reusable |

Forced regression:

1. `B2_L3_cpu_fp32_benchmark_r01` → `probe_nonfinite:17` (status still ok) **caught as expected**
2. `C1_case8_cpu_fp32_dp0p0012_benchmark_r01` → `backend_mismatch` **caught as expected**
3. `A4_L3_gpu_fp32_validate_r01` / `B2_L3_gpu_fp32_benchmark_r01` → `static_motion_diag` (x_front/vmax frozen) **caught as expected**

## Next steps (M1 entry)

1. Fix GPU diagnostics D2H/device reduction (E01/E02)  
2. Non-finite checks cover exit/status (E03)  
3. Separate host/SYCL builds + C1 identity gate (E04)  
4. B4 as first publishable COMMON candidate (taskbook §6.1)