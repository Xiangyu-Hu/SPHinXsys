# M3 / B3 limited diagnosis (2026-11-18)

## Task scope

- Only **earliest unstable tier + adjacent viable tier**; **no** L4/L5 ×3 / long trajectories.  
- History: L1–L2 all three backends ok; L3 FP32 collapse; L3 CPU64 ok; L4–L5 collapse even on CPU64.  
- Primary solid-performance candidate is already **B4**; B3 release is extra only if it passes — must not displace external B4.

## This R5 minimal set (`m2diag01`)

| Tier | Purpose | Expected |
|---|---|---|
| L2 GPU+CPU t64 benchmark T=0.5 | Re-check adjacent viable tier | EXIT:0 / PASS |
| L3 GPU+CPU FP32 benchmark | Earliest instability evidence | `timestep_collapse` (retain) |
| L3 CPU64 benchmark | Fine tier only FP64 completes | EXIT:0 / PASS |

## `m2diag01` results (2026-11-18)

| Tier | Result |
|---|---|
| L2 GPU/CPU smoke+benchmark | **PASS** (T=0.5 full run) |
| L3 GPU/CPU FP32 | **timestep_collapse** @t≈0.1 / nan (evidence retained) |
| L3 CPU64 | **PASS** (T=0.5, wall≈18 s) |

Consistent with history. Draft: `results/B3_twisting_column/releases/B3_R5_LIMITED_DIAG_DRAFT.md`.  
**Recommendation: keep primary solid-performance candidate = B4; B3 not external.**