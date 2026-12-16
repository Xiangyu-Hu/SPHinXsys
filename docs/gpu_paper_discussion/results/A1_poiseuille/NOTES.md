# A1 2D mixed Poiseuille — run log

Last updated: 2026-11-18 (R5 M2: 101-point profile + measured Δp + mass accounting; see `review_R5_20261113/07_M2_A1_PROGRESS.md`)

## R5 M2 status

- Legacy L1–L3 × three backends `*_validate_r01` kept, but profile only **15 points** → **not cleared for this revision**.  
- New code defaults `GPU_PAPER_PROFILE_POINTS=101`; pressure drop split prescribed / measured; inject/delete mass accounting.  
- Next: smoke per `08_USER_RUN_CARD_A1.md` → L1 lead → three-level matrix.

### `m2gate01` (2026-11-18)

- Completed in practice (tmux `-d`, no foreground output). 101-point profile active.  
- smoke T=0.2 fails steady-state analytic gate (EXIT:1) as expected; smoke/short runs log error only, non-blocking exit.  
- Rebuild and re-run smoke, then open L1 T=4 lead.

### `m2gate02` (passed)

| run | EXIT/VALIDATE | profile_n | u_center | Notes |
|---|---|---:|---|---|
| GPU smoke | 0 / PASS | 101 | 0→0.0084 | soft-fail steady gate (T=0.2 expected) |
| CPU t64 smoke | 0 / PASS | 101 | same | prescribed Δp=0.1; measured≈0.119 |

Ready for L1 T=4 lead.

### `m2lead01` L1 T=4 (passed)

| run | wall | 101-pt gate | L2/Uf | Linf/Uf | Q@4 vs Qa | Δp presc/meas |
|---|---:|---|---:|---:|---|---|
| GPU validate | 5.04 s | **101/101 Pass** | 0.00247 | 0.00401 | 7.84e-6 / 8.33e-6 | 0.1 / 0.078 |
| CPU t64 validate | 4.86 s | **101/101 Pass** | 0.00662 | 0.00909 | 7.80e-6 / 8.33e-6 | 0.1 / 0.066 |

EXIT:0 / VALIDATE:PASS. Steady-window Q relative error ~6–7% (physics narrative, separate from profile L2). Ready for L2/L3 matrix.

### Matrix `m2r01` L2/L3 (all passed)

| run | wall | L2/Uf | Linf/Uf | Qrel@4 |
|---|---:|---:|---:|---:|
| L2 GPU | 10.63 | 0.00485 | 0.00651 | 2.1% |
| L2 CPU t64 | 14.55 | 0.00509 | 0.00636 | 2.1% |
| L3 GPU | 24.17 | 0.00306 | 0.00411 | 0.8% |
| L3 CPU t64 | 58.62 | 0.00421 | 0.00625 | 1.0% |

All six runs (incl. L1 lead) 101/101 + VALIDATE:PASS. Draft: `releases/A1_R5_M2_HOST_DRAFT.md`.

## Conventions

| Item | Value |
|---|---|
| Physical end | **T = 4 s** (Duration V2) |
| Schedule | `schedules/A1_validate_T4_bound.json` (uniform100 + VTP 0.2/0.5/1/2/3/4) |
| Resolution | `GPU_PAPER_DH_OVER_DP`: L1=20, L2=40, L3=80 |
| VTP | **GPU FP32 L2 only** for representative fields; else `GPU_PAPER_ENABLE_VTP=0` |
| Device | GPU: `CUDA_VISIBLE_DEVICES=1`; CPU: local Threadripper |
| Binary | `test_2d_gpu_paper_a1_poiseuille` (GPU=`build/`, CPU=`build_cpu_fp32/` / `build_cpu_fp64/`) |

## Official validate matrix (all EXIT:0, velocity profile 15/15 passed)

| run_id | wall_s | max rel error | mean rel error | Notes |
|---|---:|---:|---:|---|
| `A1_L1_gpu_fp32_validate_r01` | 4.59 | 0.00338 | 0.00091 | |
| `A1_L1_cpu_fp32_validate_r01` | 17.87 | 0.00725 | 0.00508 | |
| `A1_L1_cpu_fp64_validate_r01` | 17.82 | 0.00731 | 0.00462 | |
| `A1_L2_gpu_fp32_validate_r01` | 9.80 | 0.00582 | 0.00444 | VTP copied to `runs/.../vtp/` (12 files) |
| `A1_L2_cpu_fp32_validate_r01` | 56.83 | 0.00784 | 0.00587 | |
| `A1_L2_cpu_fp64_validate_r01` | 57.70 | 0.00666 | 0.00492 | |
| `A1_L3_gpu_fp32_validate_r01` | 22.47 | 0.00670 | 0.00424 | |
| `A1_L3_cpu_fp32_validate_r01` | 210.94 | 0.00441 | 0.00293 | |
| `A1_L3_cpu_fp64_validate_r01` | 215.90 | 0.00399 | 0.00282 | |

Logs: `docs/gpu_paper_discussion/logs/gp_A1_L{1,2,3}_*.log` (L1 GPU history name `gp_A1_L1_gpu32.log`).

## Known notes

- CPU FP32 full `extra_src` legacy UDF hangs under icpx; this branch builds `shared/gpu_paper` only by default.
- Run scripts must `tee` `N=`/`Time=` to terminal; do not source oneAPI `setvars` under `set -u`.
- Inlet/outlet cumulative mass flux still marked `not_collected` (see each run’s `missing_metrics.csv`).

## Status

**A1 official L1–L3 × GPU/CPU FP32/CPU FP64 validate complete.** Next case: A2.