# DEVICE_IDENTITY_AND_CPU_BASELINE (R5 draft)

## Wrong sample: C1 declared CPU, ran CUDA

Path: `results/C1_gearbox/runs/C1_case8_cpu_fp32_dp0p0012_benchmark_r01/`

| Field | Value |
|---|---|
| run_id | `C1_case8_cpu_fp32_dp0p0012_benchmark_r01` |
| Entry script | `run_c1.sh cpu_fp32 benchmark 1.05` (tmux `c1cpu`) |
| Executable path | `.../test_3d_gearbox_real_cpu/bin/test_3d_gearbox_real_cpu` |
| manifest.backend | **cuda** |
| manifest.sycl_backend | **cuda** |
| manifest.device_name | **NVIDIA GeForce RTX 4090** |
| wall_solver_s | **26048.8** |
| Reference GPU r02 wall_solver_s | 26477.2 |
| log | `EXIT:0`, Total wall time ≈ 26048.5 s |

### Root cause (verified on server)

EinSIMO single `build/`:

```
SPHINXSYS_USE_SYCL:BOOL=ON
SPHINXSYS_SYCL_TARGETS:UNINITIALIZED=nvptx64-nvidia-cuda
```

`_cpu` target name ≠ host/TBB baseline. Directory/script names are not identity evidence.

### New baseline requirements (M1 gates in place; CPU binary build in progress)

| Build root | Requirement | Status |
|---|---|---|
| gpu-paper `build_cpu_fp32_r5` | `SPHINXSYS_USE_SYCL=OFF`, FP32 | Present (symlink→`build_cpu_fp32`) |
| gpu-paper `build_gpu_fp32_r5` | SYCL ON + CUDA | Present (symlink→`build`) |
| EinSIMO `build_cpu_fp32_r5` | `USE_SYCL=OFF` + `EXTRA_SRC=ON` | `test_3d_gearbox_real_cpu` linked |
| Startup gate | Declared CPU but GPU / SYCL=ON selected → **fail immediately** | Old tree exit 71; new tree smoke `m1host01` manifest.`backend=cpu` |

First trustworthy host short test: `C1_case8_cpu_fp32_dp0p0012_smoke_m1host01` (T=0.01, wall≈683 s, device=Threadripper 5995WX). **C1 CPU formal ×3 still forbidden** unless user explicitly starts.