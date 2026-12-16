# GPU paper test plan V3 (this branch)

Date: 2026-11-03  
Baseline: `GPU_PAPER_DEVICE_TASKS_V2` (2026-11-02)  
Revision reason: Primary executor moved to local 4090 + 64-core; industrial cases on other branch; A5 deferred; B1 geometry supplied later.

Comparison-use tags from V2: **V** physics validation, **P** precision, **R** resolution, **G** work-group, **H** hardware, **B** stage bottleneck, **C** condition consistency. Timing, manifest, throughput, and speedup definitions still follow V2 `04_DATA_CONTRACT.md` unless this file explicitly overrides.

---

## 1. Scope and division of labor

### 1.1 In scope / out of scope on this branch

| Scope | This branch |
|---|---|
| A1–A4 accuracy and physics validation | Yes (local CPU FP64/FP32 + GPU FP32) |
| A5 FSI2 GPU port and validation | **Deferred**: after main line complete |
| B1–B3 five tiers, group, local CPU/GPU performance | Yes |
| C1–C3 industrial gearbox / stirring / heated slosh | **No** (other branch; this plan only keeps interface notes) |
| Cross-GPU COMMON pairing (2080S / 3090 / H20) | Optional; freeze COMMON and handoff on local first |
| Contact factor / coverage diagnostics | Not a metric on this branch (industrial branch) |

### 1.2 Device roles (remapped vs V2)

| Device | V2 role | V3 role |
|---|---|---|
| **Local: 4090 + 64-core CPU** | (split across 3090Ti and CPU64) | **Primary executor**: shared tooling, A group, B group, local CPU baseline and thread scan, freeze bundles |
| 3090 / 3090 Ti server | Main pilot | **Optional cross-card**; skip or backfill if unstable |
| 2080S / H20 (and other GPUs) | Cross-GPU COMMON | Still cross-hardware; run COMMON×3 only after frozen bundle |
| Industrial branch / machine | C group | All industrial cases moved there |

Dual 4090 on local: **fixed GPU 1** (`CUDA_VISIBLE_DEVICES=1`, UUID `GPU-6d9732cb-5aed-bfad-6d66-736689de9900`); GPU 0 often busy — do not default to 0. Formal CPU performance baseline **64 physical cores**; thread scan as separate table.

**Execution rights**: assistant edits code and supplies full commands; **user executes**. Long runs must use tmux (`gp_*`) + file logs; after disconnect use `tmux attach` / `tail` / `scripts/check_runs.sh`. See `03_RUN_CONVENTIONS.md`.

**Source and archive**: paper cases under `tests/extra_source_and_tests/{2d,3d}_examples/test_*_gpu_paper_*`; do not instrument original `tests`/`tests_sycl` cases for paper runs; archive under `docs/gpu_paper_discussion/results/<CASE_ID>/`.

### 1.3 Paper evidence and case mapping (unbiased, three blocks equal)

| Paper evidence block | Cases on this branch | Notes |
|---|---|---|
| Correctness / accuracy | A1–A4 (A5 later) | Analytical / literature / COMSOL + FP64/FP32/GPU cross-diff |
| Scale and implementation performance | B1–B3 | Five tiers, group, stages, memory, local CPU↔GPU |
| Cross-hardware portability | B COMMON (+ optional external GPUs) | Same inputs, window, group policy |
| Industrial end-to-end | C1–C3 (other branch) | This branch only keeps data-contract and handoff compatibility |

---

## 2. Case matrix (this branch)

| ID | Case | Resolution | Local work | Other GPUs | Use | Priority |
|---|---|---|---|---|---|---|
| A1 | 2D mixed Poiseuille | L1/L2/L3 | Each tier: CPU FP64, CPU FP32, GPU FP32 ×1 | No repeat | V/P/R | P0 |
| A2 | 2D oscillating beam | L1/L2/L3 | Same as A1; L2 optional GPU FP64×1 | No repeat | V/P/R | P0 |
| A3 | Window heat D4 preferred (or mature D7) | L1/L2/L3 | Same as A2; pick one of D4/D7 | No repeat | V/P/R | P0 |
| A4 | 2D two-phase dambreak | L1/L2/L3 | Same as A1 | No repeat | V/P/R | P0 |
| A5 | 2D cylinder + flexible tail FSI2 | L1/L2/L3 | GPU port + same as A1 | No repeat | V/P/R | **P2 deferred** |
| B1 | 3D complex geometry single-res level-set / relaxation | L1–L5 | GPU five tiers×3; L3 group 32/64/128/256×3; CPU FP32 five tiers×3 | COMMON×3/card | R/G/H/B | P1 (geometry later) |
| B2 | 3D dambreak | L1–L5 | Same as B1 | COMMON×3/card | R/G/H/B | P1 |
| B3 | 3D twisting column | L1–L5 | Same as B1 | COMMON×3/card | R/G/H/B | P1 |
| C1–C3 | Industrial three | COMMON | **Skip on this branch** | Other branch | H/B/C | External |

Notes:

- B1 is **complex-geometry level-set particle generation and single-resolution relaxation** (V2 B1 / old P1). Geometry frozen with hash when user supplies assets; `barrel.stl` etc. in repo are placeholder/candidates only.
- COMMON prefer L3, must run on minimum-VRAM target card; local 4090 has plenty of VRAM — do not size COMMON so large that 2080S cannot pair.
- Work-group baseline **64** for now; if unified setting changes after scan, bump `experiment_revision` and rerun affected main performance points.

---

## 3. Local workload estimate (upper bound)

Excludes short tests, failure debug, optional profile, industrial C.

| Category | Count (approx.) | Notes |
|---|---|---|
| A1–A4 accuracy | 4×3×3 = **36** | CPU64/CPU32/GPU32 |
| A2/A3 optional GPU FP64 | **0–2** | Mid tier only |
| B five-tier GPU performance | 3×5×3 = **45** | FP32, group=unified policy |
| B L3 group scan | 3×4×3 = **36** | Reuse B point if identical to G=64 and all conditions match |
| B five-tier CPU FP32 | 3×5×3 = **45** | Formal 64-core baseline |
| CPU thread scan | B2/B3 × COMMON × {1,8,16,32,64} | Pilot ×1, formal points to 3; SMT optional |
| A5 | **+~9** (after port) | Deferred, does not block main freeze |
| **Local main line total** | **~160+** (A1–A4 + B) | Plan ceiling; trim finest tier per budget |

Per external machine (if enabled): B1–B3 COMMON×3 ≈ 9 runs (no C on this branch).

---

## 4. Execution phases (suggested order)

### Phase 0 — Inventory and isolation (first)

1. Record dual 4090 UUIDs, driver, SYCL backend, CPU topology/NUMA, compiler and deps.
2. Inventory source paths and git state; isolated experiment branch/worktree; no reset/clean of user uncommitted work.
3. Emit `source_inventory.csv` (per case repo/ref/SHA, CPU path, GPU path, reference data, status).
4. Confirm A1–A4, B2, B3 short-test build; A3 reference data and D4/D7 choice; B1 mark `geometry_pending`.

### Phase 1 — Shared collection and builds (T1)

1. Isolated builds: CPU-CK FP32, CPU-CK FP64, GPU FP32; startup prints `sizeof(Real)`, device, group, version.
2. GPU FP64 only optional for A2/A3; if unsupported mark and do not block main line.
3. runner / preflight / window timing / log parse / aggregate scripts; fix known timer closure issues (e.g. Poiseuille segment start).
4. dry-run: one case one config reproduces directory layout (V2 data contract).

**Exit criterion**: at least one fluid short test + one solid short test, CPU/GPU write required fields.

### Phase 2 — A-group accuracy (A1→A2→A3→A4; skip A5)

Per case: coarse short test → three-tier formal trajectories.

| Order | Case | Validation focus | Blocker handling |
|---|---|---|---|
| 1 | A1 Poiseuille | Analytical profile, flow rate, mass balance | Must pass; template for timing and accuracy |
| 2 | A2 beam | Frequency/amplitude/energy; optional GPU64 | Swap literature if reference unsuitable |
| 3 | A3 window | COMSOL; material interface; steady heat flux | No reference → mark pending, do not fake; pick D4 or D7 |
| 4 | A4 two-phase dam break | Interface, pressure peak, conservation | Align literature geometry and nondimensionalization |
| later | A5 FSI2 | GPU port + standard tailplate FSI | **After full main line** |

Deliverables: `A_case_validation.csv`, error plots, reference sources, raw three-tier data.

### Phase 3 — B-group scale / group / local CPU pairing

1. **B2, B3 first**: geometry and source clear; L3 short window → group scan → five tiers×3 (GPU) → same-window CPU FP32 five tiers×3.
2. **B1**: after user supplies geometry, freeze STL/scale/hash, confirm fill semantics, same flow as B2/B3.
3. Define **COMMON** (prefer L3): record N, neighbors, VRAM; if external targets include 2080S, constrain by what it can run.
4. CPU thread scan: on COMMON for B2, B3 do 1/8/16/32/64; formal report points to 3 reps.
5. Per case one representative scale profiled (add finest tier if needed); main speedup excludes sync-instrumented times.

Deliverables: `resolution_table.csv`, `group_sensitivity.csv`, `B_scaling.csv`, `cpu_thread_scaling.csv`, stage and memory curves.

### Phase 4 — Freeze bundle (non-industrial part of this branch)

Produce `experiment_bundle` (A1–A4 + B1–B3):

- Source ref / patches / dependency notes
- Inputs, initial state, resolution / COMMON / group / window / timing policy
- Run manifest, SHA256, small reference results
- `README_HARDWARE_HANDOFF` (only verified real commands)

After this, physics or timing boundary changes → bump `experiment_revision`, affected pairs pending re-run.

### Phase 5 — External COMMON (optional)

2080S / 3090 / H20 etc.: per B case COMMON×3; no private dp/window/group changes.  
OOM feedback to coordinating host, or freeze extra small COMMON and pair locally.

### Phase 6 — A5 FSI2 (deferred)

1. Port from CPU `fsi2` to CK/SYCL; no swap to floater/fish cases.
2. Fixed fluid-solid dp ratio and real tailplate layers; unified initial state.
3. Complete L1–L3 × CPU64/CPU32/GPU32; include in validation table and appendix performance if needed.

### Phase 7 — Industrial C (other branch; interface only here)

Other branch must follow same data contract: COMMON, manifest, minimum diagnostics, drop dedicated contact-factor stats, same version cross-device.  
This branch freeze bundle may reserve C directory structure but does not commit industrial assets or runs.

---

## 5. Per-case validation checklist (summary)

Field details still in V2 `05_CASE_PARAMETER_TABLES.md`.

### A1 Poiseuille
- Inputs: channel, dp, rho/mu/c, Re, inlet, probes
- Outputs: u(y), center u(t), flow rate, mass balance, step count
- Compare: analytical V; three-precision P; three-tier R

### A2 Oscillating beam
- Inputs: geometry, thickness layers, constitutive, drive, damping
- Outputs: tail displacement/velocity, frequency, amplitude, energy
- Compare: literature V; P; R; optional GPU64

### A3 Window frame
- Inputs: material zones, conductivity, Robin, steady threshold, COMSOL setup
- Outputs: probe temperature, section distribution, inner/outer heat flux, residual
- Compare: COMSOL V; P; interface refinement R

### A4 Two-phase dambreak
- Inputs: geometry, two-phase properties, gravity, interphase model, probes
- Outputs: interface, water level/front, pressure peaks and arrival, mass/mechanical energy
- Compare: experiment/literature V; P; R

### A5 FSI2 (deferred)
- Inputs: cylinder+flexible tail, fluid-solid dp, coupling/substeps, IC
- Outputs: tail trajectory, frequency/phase, pressure/viscous loads
- Compare: standard FSI literature V; P; R

### B1 Level-set + relaxation
- Fixed: geometry hash, single resolution, relaxation rules
- Per tier: dp, N, stage time, mass/iterations, memory
- Compare: R/G/H/B/C

### B2 3D dambreak
- Fixed: physical window, properties, sort/relation policy
- Per tier: N, neighbors, solver time, steps, MPPS/MNIPS, memory
- Compare: R/G/H/B/C

### B3 Twisting column
- Fixed: constitutive, initial angular velocity, window
- Per tier: solid N, relation rebuild, structural steps, energy/end motion, time and memory
- Compare: R/G/H/B/C

---

## 6. Speedup and publication rules (this branch emphasis)

1. Main speedup: `S = T_CPU_FP32 / T_GPU_FP32`, same case / input / scale / window / algorithm / output policy.
2. Local CPU and local GPU may pair directly; vs external cards table must list host — system-level comparison.
3. Forbidden: mix old paper normalized time with new results; fastest single thread scan vs GPU median of three without note; per-card private optimal group as unified baseline.
4. Incomplete → `pending`; OOM / over budget → reason; do not fill 0 for not run.
5. A-group missing reference: do not treat CPU result as independent ground truth.

---

## 7. Immediate next steps (when executing)

1. Phase 0: local hardware and `source_inventory` (commands for user to verify).  
2. Phase 1: three builds + runner/preflight; land A1 `test_2d_gpu_paper_a1_poiseuille` copy first.  
3. Phase 2: A1 coarse tier — accuracy and timing template (tmux + archive).  
4. Parallel: confirm A3 D4/D7 and COMSOL data complete.  
5. B1 geometry: receive and freeze when that stage is reached.  
6. A5, C per deferral / external scope above — not on current critical path.

---

## 8. V2 vs V3 change summary

| Item | V2 | V3 (this branch) |
|---|---|---|
| Main dev machine | 3090 Ti | Local 4090 (single UUID) + local 64-core |
| CPU formal baseline | Separate 64-core server | Local 64-core; external optional check |
| 3090 server | Pilot | Optional cross-card |
| C1–C3 | Main package | Other branch; not run here |
| A5 | With A group | P2, port after main line |
| B1 geometry | Selected in task pack | User supplies later, freeze when reached |
| External task | B+C COMMON | This branch B COMMON only (no C) |
| Which GPU | Single UUID enough | **Force GPU 1** |
| Who runs | Cursor could run | **User executes**; assistant commands only |
| Case paths | Could use original tests | Only `extra_source_and_tests` `gpu_paper` copies |
| Results | Not unified | `docs/gpu_paper_discussion/results/` |
| Disconnect | Not emphasized | tmux `gp_*` + `logs/` + `check_runs.sh` |