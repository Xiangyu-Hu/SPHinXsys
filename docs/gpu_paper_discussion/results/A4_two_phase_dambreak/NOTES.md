# A4 2D two-phase dambreak — run log

Last updated: 2026-11-18 (R5 M2: TBB + runner added; see `review_R5_20261113/13_M2_A4_PROGRESS.md`)

## R5 M2 status

- E01 sync fix shown in `m1sync01` (x_front/vmax vary in time).  
- **L1 `m2gate01`/`m2lead01`**: four runs PASS; wave front not frozen; x_front≈5.28@T=10.  
- **L2 `m2r01`**: GPU+CPU PASS; VTP archived.  
- **L3 GPU `m2r01`**: PASS (wall≈27.9 s).  
- **L3 CPU t64**: `m2r01` FAIL EXIT:139 kept; **`m2r02` PASS** (wall≈71.2 s) is official point.  
- Draft: `releases/A4_R5_M2_HOST_DRAFT.md`. Next case: **A5**.  
- Legacy `*_validate_r01` not cleared for this revision. Geometry not literature-matched.

## Conventions (Duration V2)

| Item | Value |
|---|---|
| End time | **End_Time=10** (H=g=1 → tau=t=10) |
| Schedule | `schedules/A4_validate_T10_bound.json` (0–10×100 + impact window 5.5–7.5×21; VTP 10 frames) |
| Resolution | `GPU_PAPER_DH_OVER_DP` = **LH/dp**: L1=20→dp=0.05, L2=40, L3=80 |
| VTP | GPU L2 only |
| API | **CK / SYCL** (from `tests_sycl/.../test_2d_two_phase_dambreak_ck`) |
| Geometry | **Current source** DL=5.3H, DH=2H, probe (DL,0.2); **not** paper 5.366H/2.5H/0.19H |
| Binary | `test_2d_gpu_paper_a4_two_phase_dambreak` |

## Monitoring

- Pressure: corner observer kernel interpolation `Pressure`
- Water mechanical energy: `TotalMechanicalEnergyCK`
- Phase masses, water front `x_front`, strip levels `h1`(x=LL/2)/`h2`(x=DL/2), `vmax`, `rho_dev_max`
- Paper gauge positions with geometry match: `missing` (cross-backend consistency still runnable)

## Official validate matrix

| run_id | Status | wall_s | Notes |
|---|---|---:|---|
| `A4_L1_gpu_fp32_validate_r01` | **ok** EXIT:0 | 6.55 | LH/dp=20; end time≈9.89→10 |
| `A4_L1_cpu_fp32_validate_r01` | **ok** EXIT:0 | 5.26 | L1 CPU control |
| `A4_L1_cpu_fp64_validate_r01` | **ok** EXIT:0 | 5.27 | L1 CPU control |
| `A4_L2_gpu_fp32_validate_r01` | **ok** EXIT:0 | 11.16 | LH/dp=40; VTP=1 |
| `A4_L2_cpu_fp32_validate_r01` | **ok** EXIT:0 | 15.53 | L2 CPU control |
| `A4_L2_cpu_fp64_validate_r01` | **ok** EXIT:0 | 15.79 | L2 CPU control |
| `A4_L3_gpu_fp32_validate_r01` | **ok** EXIT:0 | 27.94 | LH/dp=80 |
| `A4_L3_cpu_fp32_validate_r01` | **ok** EXIT:0 | 61.68 | L3 CPU control |
| `A4_L3_cpu_fp64_validate_r01` | **fail** EXIT:139 | — | Time≈9.82 SIGSEGV; kept as failure sample |
| `A4_L3_cpu_fp64_validate_r02` | **ok** EXIT:0 | 66.05 | Adopted officially; end time≈9.998→10 |

## Status

**A4 official L1–L3 × GPU/CPU FP32/CPU FP64 validate complete** (L3 CPU64 per r02; r01 segfault not trusted). Geometry still CK source, not paper-matched; external literature quantitative error only after frozen matched configuration.