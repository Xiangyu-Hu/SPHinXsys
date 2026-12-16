# A2 2D beam oscillation — run log

Last updated: 2026-11-18 (R5 M2: strain energy + tip post-processing + gates; see `review_R5_20261113/09_M2_A2_PROGRESS.md`)

## R5 M2 status

- Legacy `*_validate_r01/r02` kept, missing gates/strain energy → **not cleared for this revision**.  
- New code: identity/TBB/D2H; SVK `strain_energy` from `DeformationGradient`; `postprocess_a2_tip_metrics.py`.  
- Next: `10_USER_RUN_CARD_A2.md` smoke → L1 lead → L2/L3 matrix.

### `m2gate01` smoke (passed)

| run | EXIT/VALIDATE | tip_y | strain_energy |
|---|---|---|---|
| GPU | 0 / PASS | ~0→−0.096 | 0→2.73 (finite) |
| CPU t64 | 0 / PASS | same | same |

Ready for L1 T=2 lead.

### `m2lead01` L1 T=2 (passed)

| run | wall | tip_y peak | window amp (0.8–1.9) | period | downsample stride2/4 Δamp |
|---|---:|---:|---:|---:|---|
| GPU | 23.4 s | ±0.113 | 0.1126 | 0.278 s | −0.5% / −1.8% |
| CPU t64 | 15.6 s | ±0.113 | 0.1126 | 0.278 s | same order |

EXIT:0 / VALIDATE:PASS; finite strain energy. GPU↔CPU tip match. Ready for L2/L3.

### Matrix `m2r01` L2/L3 (all passed)

| run | wall | tip± | window amp | period |
|---|---:|---|---:|---:|
| L2 GPU | 27.5 s | ±0.110 | 0.110 | 0.267 |
| L2 CPU t64 | 49.4 s | ±0.110 | 0.110 | 0.267 |
| L3 GPU | 57.6 s | ±0.110 | 0.109 | 0.265 |
| L3 CPU t64 | 190.0 s | ±0.110 | 0.109 | 0.265 |

All six runs (incl. L1) PASS; downsample stride4 Δamp≈1.7–1.8%. Draft: `releases/A2_R5_M2_HOST_DRAFT.md`.

## Conventions (Duration V2)

| Item | Value |
|---|---|
| Physical end | **T = 2 s** |
| Schedule | `schedules/A2_validate_T2_bound.json` (0–2s×100 + 0.8–1.9s window×100 merged; VTP 8 frames) |
| Resolution | `GPU_PAPER_DH_OVER_DP` = **PH/dp**: L1=10, L2=20, L3=40 (source default PH/10) |
| VTP | GPU FP32 L2 only |
| Reference | ENOG 2023 §4.1; period/amplitude post-processing; declare if source algorithm ≠ paper |
| Binary | `test_2d_gpu_paper_a2_oscillating_beam` |

## Official validate matrix

| run_id | Status | wall_s | Notes |
|---|---|---:|---|
| `A2_L1_gpu_fp32_validate_r01` | **void** | — | 2026-11-04: `acoustic_dt→0` hang (recomputed LinearCorrectionMatrix) |
| `A2_L1_gpu_fp32_validate_r02` | **ok** EXIT:0 | 13.33 | T→2 s; PH/dp=10; VTP=0; tip_y≈±0.113 |
| `A2_L1_cpu_fp32_validate_r01` | **ok** EXIT:0 | 15.15 | GPU L1 control |
| `A2_L1_cpu_fp64_validate_r01` | **ok** EXIT:0 | 15.92 | GPU L1 control |
| `A2_L2_gpu_fp32_validate_r01` | **ok** EXIT:0 | 27.12 | PH/dp=20; VTP=1; fields archived `runs/.../vtp/` |
| `A2_L2_cpu_fp32_validate_r01` | **ok** EXIT:0 | 45.71 | L2 CPU control |
| `A2_L2_cpu_fp64_validate_r01` | **ok** EXIT:0 | 50.04 | L2 CPU control |
| `A2_L3_gpu_fp32_validate_r01` | **ok** EXIT:0 | 57.01 | PH/dp=40; VTP=0 |
| `A2_L3_cpu_fp32_validate_r01` | **ok** EXIT:0 | 172.12 | L3 CPU control |
| `A2_L3_cpu_fp64_validate_r01` | **ok** EXIT:0 | 210.03 | L3 CPU control |

## Status

**A2 official L1–L3 × GPU/CPU FP32/CPU FP64 validate complete.** tip_y consistent across backends (L1≈±0.113, L2/L3≈±0.110). ENOG period/amplitude post-processing and strain energy still `not_collected`. Next case: A3.

After each official run, append a row here; results go to `runs/<run_id>/`, do not overwrite. Re-run with new `run_id` (e.g. `_r02`); do not overwrite voided directories unless explicitly agreed.