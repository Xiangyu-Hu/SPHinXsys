# R5 M1 Progress (4090 host)

Updated: 2026-11-18

## Completed

| Item | Status | Evidence |
|---|---|---|
| M0 historical audit | Done | `00_M0_INVENTORY.md` + `audit_existing_runs.py` |
| Host D2H sync helper | Done | `tests/.../gpu_paper/gpu_paper_host_sync.h` (include after `sphinxsys.h`) |
| A4/B2 `prepareForOutput` before diagnostics | Done | Short test `m1sync01`: `vmax`/`x_front` vary in time (E01) |
| A3 heat flux (E02) | Done | CK field renamed to `TransferFrom{ContactBody}`; D2H before host Average; `m1heat01` internal/external heat flux non-zero |
| Startup identity gate (binary) | Done | `assertGpuPaperBackendIdentity()` + `GPU_PAPER_EXPECT_BACKEND` |
| Startup identity gate (CMake / C1) | Done | `assert_build_identity.sh`; `run_c1.sh cpu_fp32` on SYCL=ON tree **exit 71** |
| `validate_run_outputs.py` | Done | Catches C1 identity conflict, B2 NaN×17; short tests A4/B2 pass |
| R5 build aliases | Temporary | `build_cpu_fp32_r5 → build_cpu_fp32`; `build_gpu_fp32_r5 → build` |
| EinSIMO host tree | Done | `build_cpu_fp32_r5`: `USE_SYCL=OFF` `USE_FLOAT=ON` `EXTRA_SRC=ON`; `test_3d_gearbox_real_cpu` linked; short test `C1_..._smoke_m1host01` **backend=cpu / Threadripper** |

## Verification snapshot

```text
# Historical bad samples
validate C1_case8_cpu_fp32_..._r01 → identity_mismatch:declared_cpu_actual_gpu (rc=1)
validate B2_L3_cpu_fp32_benchmark_r01 → probe_nonfinite:17 mechanical_energy (rc=1)
run_c1.sh cpu_fp32 smoke → FATAL USE_SYCL=ON (rc=71)

# M1 short tests (CUDA_VISIBLE_DEVICES=1)
A4_L1_gpu_fp32_validate_m1sync01  vmax 0→0.425, x_front 1.975→2.032  EXIT:0
B2_L1_gpu_fp32_smoke_m1sync01     vmax 0→0.343, x_front 1.95→2.000   EXIT:0
A3_D4_L1_gpu_fp32_smoke_m1heat01  heat_in last≈692, heat_ex last≈-669 EXIT:0
C1_case8_cpu_fp32_dp0p0012_smoke_m1host01  backend=cpu device=Threadripper 5995WX wall≈683s @T=0.01  EXIT:0
```

## User short-test feedback (2026-11-17)

| run | EXIT | VALIDATE | Notes |
|---|---|---|---|
| `B4_L1_gpu_fp32_smoke_m1gate01` | 0 | PASS | N=648; `deflection_y`/`kinetic_energy` vary in time |
| `B4_L4_gpu_fp32_smoke_m1gate01` | 0 | PASS | N=331776 (COMMON scale); T=0.1 wall≈5.9 s; tip/KE motion normal |
| `B4_L1_..._m1vtp0` / `m1vtp1` | 0 | PASS | VTP off/on tip·KE **pointwise identical** (max\|Δ\|=0); diagnostics do not depend on VTP |
| `B4_L4_gpu_fp32_validate_m1lead01` | 0 | PASS | T=1 full-length lead wall≈62 s; deflection/KE finite and moving throughout |

→ B4 GPU: smoke + VTP paired + T=1 lead all pass; ready to discuss formal COMMON ×3 (still requires explicit user launch).

### B4 L4 GPU ×3 (formal, completed)

| run | wall_s | EXIT | VALIDATE | deflection_y last |
|---|---:|---|---|---:|
| r01 | 62.290 | 0 | PASS | −0.039684 |
| r02 | 62.556 | 0 | PASS | −0.039676 |
| r03 | 62.542 | 0 | PASS | −0.039665 |

Median wall ≈ **62.54 s** (spread ≈0.43%); N=331776; NaN=0; physics consistent with `m1lead01`.

### B4 L4 CPU32 ×3 (formal, completed)

| run | wall_s | EXIT | VALIDATE | backend | deflection_y last |
|---|---:|---|---|---|---:|
| r01 | 398.888 | 0 | PASS | cpu_ck | −0.039668 |
| r02 | 411.933 | 0 | PASS | cpu_ck | −0.039668 |
| r03 | 413.752 | 0 | PASS | cpu_ck | −0.039668 |

Median wall ≈ **411.9 s** (spread ≈3.6%). Speedup vs GPU median ≈ **6.59×**; tip end-state CPU/GPU relative diff ≈ **0.021%**.  
**Note**: older CPU×3 without pinned threads (suspected 128) is reference only. Formal baseline completed:

### B4 L4 CPU32 @ t64 ×3 (formal)

| run | wall_s | tbb | VALIDATE | tip last |
|---|---:|---:|---|---:|
| t64_r01 | 454.438 | 64 | PASS | −0.039665 |
| t64_r02 | 467.059 | 64 | PASS | −0.039677 |
| t64_r03 | 466.059 | 64 | PASS | −0.039682 |

Median ≈ **466.1 s** → vs GPU 62.54 s ≈ **7.45×**. Release draft elevated for external card: `results/B4_passive_cantilever/releases/B4_L4_R5_HOST_DRAFT.md`.

## B2 R5 (recorded)

See `results/B2_dambreak/releases/B2_R5_HOST_DRAFT.md` + `04_HOST_COMMON_STATUS.md`:  
GPU L3 ×3 COMMON (≈9.60 s); L2 CPU/GPU same-tier comparison (≈1.56×); L3 CPU not an official point.

## B1 R5 (recorded)

See `results/B1_stanford_bunny/releases/B1_L2_R5_HOST_DRAFT.md`: L2 GPU/CPU t64 ×3 all PASS; wall ≈6.04×.

## External card bundle

`releases/R5_COMMON_B4B2B1_2026-11-18.zip` ready (B4→B2→B1).

## Still pending / user execution

1. External machines pick up zip and return results; host next slice **A-group physics (M2)**.  
2. Optional: `02_USER_RUN_CARD.md` §3c VTP; §2 historical bad-sample self-check.  
3. A3 heat flux still `Average` proxy; physical units deferred to M2.  
4. M1 §4.6 remaining: device-vs-host reduction check, B4 instrumentation overhead.  
5. C1 CPU formal ×3 still forbidden.

## Explicitly forbidden

- Using `C1_case8_cpu_fp32_dp0p0012_benchmark_r01` as CPU baseline.
- Running formal points declared `cpu_fp32` on EinSIMO single SYCL=ON `build/` again.
- Computing speedup from failed B2 L3 CPU points or cross-tier (L2 CPU vs L3 GPU).