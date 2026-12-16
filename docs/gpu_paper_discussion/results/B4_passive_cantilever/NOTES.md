# B4 passive NeoHookean cantilever beam

Last updated: 2026-11-07 (CK/SYCL case initial build; physical damping not yet available)

## Source and differences

| Item | Value |
|---|---|
| Classic | `tests/3d_examples/test_3d_passive_cantilever_neohookean` |
| GPU paper | `test_3d_gpu_paper_b4_passive_cantilever` (SPHSolver CK) |
| Material | NeoHookean: ρ=1265, E=5e4, ν=0.45 |
| Driving | Gravity g=9.8 (`GravityForceCK`) |
| **Damping** | Classic has `DampingProjectionInner(μ=50)`; **no CK equivalent → omitted for now** (meta `physical_damping=omitted_no_CK`) |
| Geometry | PL=0.1, PH=PW=0.04, SL=0.02; free-end probe (PL,PH,PW) |

## Conventions (Duration V2, B3-style)

| Item | Value |
|---|---|
| End time | **End_Time=1.0 s** (smoke default 0.1) |
| Resolution | `PH/dp`: L1=**6** (source), L2=12, L3=24, L4=48, L5=96 |
| Three backends | `gpu_fp32` / `cpu_fp32` / `cpu_fp64` |
| Binary | `test_3d_gpu_paper_b4_passive_cantilever` |
| GPU | `CUDA_VISIBLE_DEVICES=1` |
| Probes | tip displacement/velocity, `deflection_y`, kinetic energy |

## Official matrix

|  | GPU FP32 | CPU FP32 | CPU FP64 |
|---|---|---|---|
| L1 smoke | **ok** | **ok** | **ok** |
| L1 bench | **ok** | **ok** | **ok** |
| L2 bench | **ok** | **ok** | **ok** |
| L3 bench | **ok** | **ok** | **ok** |
| L4 bench | **ok** | **ok** | **ok** |
| L5 bench | **ok** | **ok** | **ok** |

L1 smoke three ends tip `deflection_y@0.1` match (≈-5.32e-2). Without physical damping, T=1 displacement oscillates; benchmark@1.0 defl≈-2.06e-2 is dynamic, not static deflection.

**L2** (N_lattice=5184, PH/dp=12, T=1): all `status=ok`; tip `defl_y@1.0` ≈ −6.02e-2 (CPU32/64/GPU rel diff <0.3%). `wall_solver`: CPU32=2.31 s, CPU64=2.84 s, GPU=1.33 s (GPU vs CPU32 ≈ **1.74×**; at L1 GPU was slower than CPU).

**L3** (N_lattice=41472, PH/dp=24, T=1): all `status=ok`; tip `defl_y@1.0` ≈ −5.30e-2 (three ends nearly coincident). `wall_solver`: CPU32=23.0 s, CPU64=31.2 s, GPU=3.77 s (GPU vs CPU32 ≈ **6.09×**).

| Level | N | CPU32 | CPU64 | GPU | GPU/CPU32 |
|---|---|---|---|---|---|
| L1 | 648 | 0.48 s | 0.52 s | 0.60 s | 0.81× |
| L2 | 5184 | 2.31 s | 2.84 s | 1.33 s | 1.74× |
| L3 | 41472 | 23.0 s | 31.2 s | 3.77 s | **6.09×** |
| L4 | 331776 | 395 s | 561 s | 62.0 s | **6.37×** |
| L5 | 2654208 | 7145 s | 9803 s | 1069 s | **6.69×** |

**L4** (N_lattice=331776, PH/dp=48, T=1): all `status=ok`; tip `defl_y@1.0` ≈ −3.97e-2 (rel diff <0.03%). `wall_solver`: CPU32=395 s, CPU64=561 s, GPU=62.0 s.

**L5** (N_lattice=2654208, PH/dp=96, T=1): all `status=ok`; tip `defl_y@1.0` ≈ −3.22e-2 (CPU32/64 rel diff ≈0.02%). `wall_solver`: CPU32=7145 s (≈2.0 h), CPU64=9803 s (≈2.7 h), GPU=1069 s (≈18 min; vs CPU32 ≈ **6.69×**).

## Workflow

```bash
# GPU
cd /home/yongchuan/SPHinXsys-gpu-paper/build && cmake .. >/dev/null && ninja test_3d_gpu_paper_b4_passive_cantilever
# CPU
cd /home/yongchuan/SPHinXsys-gpu-paper/build_cpu_fp32 && cmake .. >/dev/null && ninja test_3d_gpu_paper_b4_passive_cantilever
cd /home/yongchuan/SPHinXsys-gpu-paper/build_cpu_fp64 && cmake .. >/dev/null && ninja test_3d_gpu_paper_b4_passive_cantilever

env RUN_SUFFIX=r01 bash /home/yongchuan/SPHinXsys-gpu-paper/docs/gpu_paper_discussion/scripts/run_b4.sh L1 cpu_fp32 smoke
```

## Status

| Item | Notes |
|---|---|
| case wiring | built |
| compile/short test | **L1–L5 three-end bench complete** |
| vs classic | missing physical damping; declare in quantitative comparison |