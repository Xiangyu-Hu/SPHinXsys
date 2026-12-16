# B2 3D dambreak — R5 host draft release

Date: 2026-11-18  
Status: **Host draft ready for external benchmark pre-build** (tiered configuration; see below)

## Configuration summary

| Item | Value |
|---|---|
| case | B2 CPC geometry dambreak (CK/SYCL) |
| T_end | 10 s |
| precision | FP32 |
| VTP | off (official) |
| GPU | CUDA_VISIBLE_DEVICES=1, group default 64 |
| CPU | `GPU_PAPER_NUM_THREADS=64` (TBB) |
| Acceptance | `post_validate_run.sh` |

## Tiering strategy (important)

| Purpose | Level | Notes |
|---|---|---|
| **GPU performance COMMON** | **L3** (LH/dp=40) | Primary external comparison point |
| **CPU↔GPU same-resolution control** | **L2** (LH/dp=20) | Fair speedup ratio |
| L3 CPU FP32 | **Not an official point** | Two validate runs failed with non-finite values at t≈4–5 |

Historical `B2_L3_cpu_fp32_benchmark_r01` (marked ok despite NaN) remains void; new gates catch this.

## Accepted official runs

### GPU L3 ×3 (COMMON)

| run_id | wall_s | xmax last |
|---|---:|---:|
| `B2_L3_gpu_fp32_benchmark_r01` | 9.598 | 5.372 |
| `B2_L3_gpu_fp32_benchmark_r02` | 9.572 | 5.373 |
| `B2_L3_gpu_fp32_benchmark_r03` | 9.709 | 5.372 |

Median wall ≈ **9.60 s** (spread ≈1.4%). Lead `m2lead01` PASS.

### L2 same-level control ×3

| End | run prefix | median wall_s | median tip final |
|---|---|---:|---:|
| GPU | `B2_L2_gpu_fp32_benchmark_r0*` | **3.04** | 5.339 |
| CPU t64 | `B2_L2_cpu_fp32_benchmark_r0*` | **4.73** | 5.342 |

Same-level speedup CPU/GPU ≈ **1.56×** (L2 too small for GPU saturation; expected). Tip relative difference ≈0.05%.

### Gate / failure evidence

| run | Result |
|---|---|
| smoke `m2gate01` L1/L2/L3 GPU + L1 CPU | All PASS; `x_front`/`vmax` vary in time |
| `B2_L3_cpu_fp32_validate_m2lead01` | FAIL @ t≈4.34, `mech_e=nan` |
| `B2_L3_cpu_fp32_validate_m2cpu_retry` | FAIL @ t≈5.20, `acoustic_dt=-nan` |
| `B2_L2_cpu_fp32_validate_m2cpuL2` | PASS, wall≈4.72 s |

## External benchmark

- `ready_for_external_benchmark` (GPU L3): **true**
- If external CPU benchmark needs same-precision control: use **L2 t64** like the host; do not publish L3 CPU long runs
- Legacy group scan (L3 g32/64/128/256) historical; this revision primary comparison group=64

## Explicitly excluded

- Do not compute speedup from L3 CPU failures / historical NaN points  
- Do not divide L2 CPU wall by L3 GPU wall as speedup  