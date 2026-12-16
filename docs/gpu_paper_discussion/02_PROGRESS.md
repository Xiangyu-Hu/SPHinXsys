# Execution progress

Last updated: 2026-11-09

Status vocabulary: `not_started` | `in_progress` | `blocked` | `deferred` | `done` | `na_other_branch`

## 1. Phase overview

| Phase | Content | Status | Notes |
|---|---|---|---|
| Phase 0 | Inventory and isolation | done | Local 2×4090 + 5995WX confirmed |
| Phase 0b | Pre-run instrumentation gate (282-field skeleton + observers + missing policy) | done | recorder + missing policy + A1/A2 copies |
| Phase 1 | Shared build and short-test acceptance (non-formal) | done | A1 pipeline verified; A2 awaits user short-test build |
| Phase 2 | 2D Poiseuille → beam → window → two-phase dam break formal accuracy | done | A1–A4 formal matrix complete; A5 deferred |
| Phase 3 | B-group scale / group / CPU | in_progress | B2 main tiers exist; B3 started; B1 geometry deferred |
| Phase 4 | Freeze bundle on this branch | not_started | Excludes industrial C |
| Phase 5 | External COMMON | not_started | Optional |
| Phase 6 | A5 FSI2 port | done | L1–L3 share validate all three backends |
| Phase 7 | Industrial C1–C3 | in_progress | C1 GPU×3 done (median 26477 s); CPU/external TBD; see `results/C1_gearbox/C1_DEVICE_HANDOFF.md` |

## 2. Case progress

| ID | Status | Blocker / dependency | Next action |
|---|---|---|---|
| A1 2D Poiseuille | done | L1–L3 × GPU/CPU32/CPU64 validate all EXIT:0 | See `results/A1_poiseuille/NOTES.md` |
| A2 2D oscillating beam | done | L1–L3 × GPU/CPU32/CPU64 validate all EXIT:0 | See `results/A2_oscillating_beam/NOTES.md` |
| A3 window heat D4 | done | L1–L3 × GPU/CPU32/CPU64 validate all EXIT:0 | See `results/A3_windows_frame_D4/NOTES.md` |
| A4 2D two-phase dam break | done | L3 CPU64 r01 segfault; formal uses r02 | See `results/A4_two_phase_dambreak/NOTES.md` |
| A5 cylinder + flexible tail FSI2 | done | **L1–L3 × three-way share validate all ok** | Local P0 closed; may proceed to B×3 |
| B1 | in_progress | GPU L1–L3 bench OK; L4 GPU=`ILLEGAL_ADDRESS`@inner_relation (same uint32) | L4/L5 GPU blocked; ×3 or close with notes |
| B2 | in_progress | L4/L5 CPU unstable | GPU L1–L5 + CPU L1–L3 usable; L5 CPU killed; move to B3 |
| B3 | in_progress | **15/15 r01 matrix complete**; usable L1–L2 three-way + L3-64; L4/L5 all collapse | ×3 or damping investigation TBD |
| B4 | done | **L1–L5 × GPU/CPU32/CPU64 bench all ok** | ×3 or close with notes |
| C1 | in_progress | T=**1.05 s**; CF off; **GPU FP32 ×3 done** median **26477.2 s** | CPU×3 / add VTP; handoff: `results/C1_gearbox/C1_DEVICE_HANDOFF.md` |
| C2 | na_other_branch | Industrial branch | — |
| C3 | na_other_branch | Industrial branch | — |

## 3. Local hardware record

| Item | Value |
|---|---|
| GPU | 2× NVIDIA GeForce RTX 4090, 24564 MiB each |
| Formal GPU | **GPU 1**, UUID `GPU-6d9732cb-5aed-bfad-6d66-736689de9900` (`CUDA_VISIBLE_DEVICES=1`) |
| Do not use | GPU 0 (often busy) |
| CPU | AMD Ryzen Threadripper PRO 5995WX, 64 cores / 128 threads |
| Host role | Main development + local CPU/GPU pairing; user executes commands |

## 4. Discussion conclusion log

| Date | Conclusion |
|---|---|
| 2026-11-03 | Primary execution on local 4090+64-core; 3090 unstable demoted to optional |
| 2026-11-03 | Industrial C group not on this branch; separate branch |
| 2026-11-03 | A5 after rest of content before GPU port |
| 2026-11-03 | B1 geometry later; correctness / cross-hardware / industrial equally important for paper |
| 2026-11-03 | V3 test plan: `01_TEST_PLAN_V3.md` |
| 2026-11-03 | Force GPU 1; assistant does not self-run; cases in `extra_source_and_tests` `gpu_paper` copies; results in `results/`; tmux disconnect-safe → `03_RUN_CONVENTIONS.md` |
| 2026-11-03 | Sampling frequency policy: performance summary + dense A-group probes; `04_SAMPLING_POLICY.md` |
| 2026-11-03 | V4 task pack read; notes in `05_V4_REVIEW_NOTES.md`; frequencies per V4 docs 11/12/case cards pending confirm |
| 2026-11-03 | User confirm: follow V4 frequencies; instrumentation/observers ready once before formal runs; tooling unified missing; FSI2 deferred → `06_PRE_RUN_INSTRUMENTATION_GATE.md` |
| 2026-11-03 | Adopt duration/outputs V2: physical duration from that file; A1 formal end 4 s; `08_DURATION_OUTPUTS_V2_ALIGNMENT.md` |
| 2026-11-04 | A1 L1–L3 × GPU FP32 / CPU FP32 / CPU FP64 formal validate complete; matrix in `results/A1_poiseuille/NOTES.md` |
| 2026-11-04 | Run scripts use `tee`: user terminal/`tmux attach` sees timesteps; assistant does not run simulations |
| 2026-11-04 | Start A2: `test_2d_gpu_paper_a2_oscillating_beam`, T=2, PH/dp L1/L2/L3=10/20/40 |
| 2026-11-04 | A2 L1–L3 × GPU/CPU FP32/CPU FP64 formal validate complete; `results/A2_oscillating_beam/NOTES.md` |
| 2026-11-04 | Start A3: **D4** (D7 deferred); pseudo-time 0.02; `test_2d_gpu_paper_a3_windows_frame_D4` |
| 2026-11-04 | A3 D4 L1–L3 × GPU/CPU FP32/CPU FP64 formal validate complete |

| 2026-11-04 | A4 L1–L3 formal matrix complete (L3 CPU64 per r02) |
| 2026-11-04 | Start B2: `test_3d_gpu_paper_b2_dambreak`, T=10, LH/dp L1–L5=10/20/40/80/160 |

| 2026-11-05 | Abort B2 L5 CPU; start B3 `test_3d_gpu_paper_b3_twisting_column` T=0.5 |

| 2026-11-05 | Start A5: `test_2d_gpu_paper_a5_fsi2` (classic SPH; T=200; GPU 1) |

| 2026-11-06 | B1: wire StanfordBunny_fixed.stl (sha256 a1b1badb…), create `test_3d_gpu_paper_b1_particle_relaxation`
| 2026-11-06 | B1: domain from bunny AABB; drop Extrude, STL solid body-fitted; separate wall time levelset / particle_gen / relax |
| 2026-11-05 | A3/A5 formal migration SYCL/CK: library adds Robin+LocalIsotropic InterParticleCoeff; A5 uses emitter/disposer |
| 2026-11-07 | B4 L1–L5 three-way bench complete; local close strategy: A5 L2/L3 first, then B×3/group, external only COMMON×3 |
| 2026-11-07 | A5 L1–L3 share three-way complete; B GPU usable tier r02: B1×3+B2×5+B3×2+B4×5 = 15/15 ok |
| 2026-11-07 | B GPU usable tier r03 also 15/15 ok; except B1-L3/B2-L3 spread mostly <4%; proceed CPU FP32 ×3 |
| 2026-11-08 | CPU32 ×3: B1/B3/B4(L1–L4) complete; B2-L3 r03/r04 non_finite, report ×2 from r01/r02 |
| 2026-11-08 | Move A3/A5 library patches out of `src/` → `extra_src/shared/gpu_paper/`; wire B2+B4 `GPU_PAPER_GROUP` |

## 5. Local (4090) close checklist — minimize external workload

Goal: finish everything possible locally; external cards only **B-group COMMON×3** (~3 runs per card per case), no resolution scan / A group / A5 on external.

| Priority | Item | Status | Notes |
|---|---|---|---|
| P0 | **A5 L2/L3** three-way validate (shared Reload) | **done** | L1–L3 complete |
| P1 | B usable tiers **×3** (r02/r03) | GPU done; CPU32 usable tiers done (**B2-L3 only ×2**) | Optional: B4-L5 CPU×3 / group / COMMON bundle |
| P1 | B **L3 group** scan (B2+B4) | **24/24 ok** | G↑ slight speedup; main table still G=64; see `GROUP_SCAN_NOTES.md` |
| P2 | COMMON freeze + handoff bundle | After P0/P1 | External runs only that point |
| — | B1 L4+/B2 L4+CPU/B3 fine-tier collapse | **blocked closed** | No re-run; noted |
| — | C1–C3 | Other branch | Not on local branch |

## 6. Items for your confirmation / supply

- [ ] A3 final D4 vs D7 (depends on local GPU maturity and COMSOL completeness)
- [x] B1 complex geometry file (StanfordBunny_fixed.stl frozen)
- [ ] External card list and priority (which of 2080S / 3090 / H20 need pairing)

When updating this file: change row status and append one line to “Discussion conclusion log” so verbal agreements are not lost.