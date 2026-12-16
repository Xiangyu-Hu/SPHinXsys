# M2 / A1 progress (2026-11-18)

## Taskbook vs old results

| Item | Old state | This round |
|---|---|---|
| Common endpoint T=4 s | Had L1–L3 × GPU/CPU32/CPU64 validate | Keep; **re-run on new revision** for M2 release |
| Profile point count | **15** (NOTES said 15/15 pass) | Default **101** (`GPU_PAPER_PROFILE_POINTS`) |
| u_center / Q | Present | Keep; Q still from profile trapezoidal integral |
| Pressure drop | Prescribed BC only | Add inner/outer station **measured Δp**, separate from prescribed |
| Inlet/outlet mass | `not_collected` | Accumulate mass from inject/delete particle counts (ρ₀·dp²) |
| R5 gates | None | identity / TBB / prepareForOutput / post_validate |

Old `A1_*_validate_r01` **not** physics-release evidence for this revision (15-point profile).

## Code

- `mixed_poiseuille_flow.cpp`: 101-point profile, pressure stations, mass accumulation, host sync, identity, TBB  
- `run_a1_validate.sh`: `build_*_r5`, EXPECT_BACKEND, RUN_SUFFIX, threads, VALIDATE  

## User short-test card

See `08_USER_RUN_CARD_A1.md`.

## Matrix results (2026-11-18)

GPU FP32 + CPU FP32 t64 × L1/L2/L3 all PASS (101 points). Details: `results/A1_poiseuille/releases/A1_R5_M2_HOST_DRAFT.md`.

Optional: add CPU FP64 three tiers. Next case: **A2**.