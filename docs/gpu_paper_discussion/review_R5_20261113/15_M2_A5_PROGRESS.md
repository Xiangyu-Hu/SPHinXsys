# M2 / A5 Progress (2026-11-18)

## Task spec vs status

| Item | Status |
|---|---|
| End_Time=200; amplitude window 175–200 | Convention fixed; legacy `share01` may cross-check |
| Shared Reload (same particle ID/geometry) | Runner supports publish/install |
| Tip displacement/velocity, load | Probes include tip_* |
| emitter/disposer vs classical periodic | Boundary adaptation documented; no “chaos” exemption |
| ALIGN (fixed dt + sort off) | **Diagnostic only**; not used for official baseline |
| R5 TBB / `build_*_r5` / post_validate | Filled in; L1 `m2*` PASS |
| L2 `m2r01` | **PASS** (GPU+CPU t64) |
| L3 `m2r01` | **PASS** (GPU+CPU t64) |

Legacy `*_share01` / `*_ck*` **not** accepted for this revision release.

## L1 `m2share` / `m2gate` / `m2lead` (passed)

Shared Reload sha256=`82513a44…daf7f147` (consistent install on both ends). `ALIGN` off.

| run | EXIT / VALIDATE | wall_s | tip_disp_y full-window half-amplitude | 175–200 half-amplitude |
|---|---|---:|---:|---:|
| GPU smoke | 0 / PASS | 0.31 | (short) | — |
| CPU t64 smoke | 0 / PASS | 0.29 | (short) | — |
| GPU validate | 0 / PASS | 42.0 | ≈0.344 | ≈0.344 |
| CPU t64 validate | 0 / PASS | 39.3 | ≈0.310 | ≈0.242 |

Tip motion present, not frozen. GPU↔CPU amplitudes same order; phase may differ (emitter/disposer + no ALIGN, expected).

## L2 `m2share` / `m2r01` (passed)

Shared Reload sha256=`475196de…735cbb76`. VTP archived `.../m2r01/vtp/`.

| run | EXIT / VALIDATE | wall_s | tip_disp_y half-amplitude | 175–200 half-amplitude |
|---|---|---:|---:|---:|
| GPU validate | 0 / PASS | 85.1 | ≈0.809 | ≈0.802 |
| CPU t64 validate | 0 / PASS | 120.2 | ≈0.784 | ≈0.784 |

L2 amplitude clearly above L1 (grid difference; task spec requires quantify before explaining).

## L3 `m2share` / `m2r01` (passed)

Shared Reload sha256=`295f1ae1…c9c32d6b`.

| run | EXIT / VALIDATE | wall_s | tip_disp_y half-amplitude | 175–200 half-amplitude |
|---|---|---:|---:|---:|
| GPU validate | 0 / PASS | 187.3 | ≈0.910 | ≈0.910 |
| CPU t64 validate | 0 / PASS | 471.8 | ≈0.907 | ≈0.907 |

L1–L3 matrix complete; L3 GPU↔CPU half-amplitudes nearly match. Draft: `results/A5_fsi2/releases/A5_R5_M2_HOST_DRAFT.md`. **A1–A5 M2 host physics complete.**