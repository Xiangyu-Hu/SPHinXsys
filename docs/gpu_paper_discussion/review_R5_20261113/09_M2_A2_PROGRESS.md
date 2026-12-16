# M2 / A2 progress (2026-11-18)

## Taskbook vs old results

| Item | Old state | This round |
|---|---|---|
| T=2 tip/KE | Had L1–L3 matrix | Keep; **new revision** for release |
| Strain energy | `not_collected` | SVK strain energy from `DeformationGradient` (host) |
| Amplitude/frequency/phase | No postprocess | `postprocess_a2_tip_metrics.py` (0.8–1.9 + downsample) |
| ENOG table error | missing | Still postprocess comparison; do not write fake errors |
| R5 gates | None | identity / TBB / prepareForOutput / validate |

## User card

See `10_USER_RUN_CARD_A2.md`.

## Matrix results (2026-11-18)

L1–L3 × GPU/CPU t64 all PASS. Details: `results/A2_oscillating_beam/releases/A2_R5_M2_HOST_DRAFT.md`. Next case: **A3**.