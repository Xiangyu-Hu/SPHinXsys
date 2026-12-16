# M5 release index + B4 replacing B3 recommendation (2026-11-18)

## HOST / external packs safe to cite

| Item | Path | ready_for_external |
|---|---|---|
| B4/B2/B1 COMMON external pack | `releases/R5_COMMON_B4B2B1_2026-11-18/` (+ `.zip`) | **true** (three cases) |
| A1–A5 M2 host drafts | each `results/A*/releases/*_R5_M2_HOST_DRAFT.md` | false (host physics, not external performance) |
| A-group wrap-up | `17_A_GROUP_M2_ROUNDUP_2026-11-18.md` | — |

Full M5 directory contract (`release.json` / `acceptance_policy` / `run_common_suite.sh`) still to be filled per template; **current external baseline is the released zip**.

## B4 replacing B3 (recommendation)

| Dimension | B3 twisting column | B4 passive cantilever |
|---|---|---|
| Fine-tier stability | L3+ FP32 collapse; L4/L5 collapse even on CPU64 | L4 GPU/CPU usable for COMMON |
| External | **No** official B3 this round | Released; order B4→B2→B1 |
| Physical damping | — | Declared omission of classical damping (no CK) |
| Paper solid-performance main table | Not recommended as primary | **Recommended** |

**Recommendation**: paper solid performance should use **B4** as primary; B3 only as limited diagnosis / historical cross-check — not external until physics accepted on all tiers.