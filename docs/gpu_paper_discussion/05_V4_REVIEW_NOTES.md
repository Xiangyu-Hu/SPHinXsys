# V4 plan read-through notes and local alignment (discussion draft)

Date: 2026-11-03  
Source: `GPU_PAPER_DEVICE_TASKS_V4_2026-11-03.zip`  
Status: Read in full; **have not** replaced the whole local execution plan with V4 (pending discussion confirmation).

---

## 1. V4 substantive upgrades vs V2 / local coarse sampling

V4 mainly fixes “principles without executable rules”: frequencies as **executable naming rules**, plus case cards, config matrix, bind scripts, and synthetic examples.

| Capability | V4 approach |
|---|---|
| Curve sampling | `uniform100` / `cycles100` / `event100` / `window51` / `industrial51` / `iterations100` |
| Field output | `transient5` / `cycle8` / `event8` / `evolution8` / `iterations8` / `industrial8`; **representative trajectories only**, default 5–8 sets, ≤10 |
| Binding | `tools/freeze_output_schedule.py`: after pilot freeze T/S/P/[a,b]/W/I, emit absolute-time JSON |
| Layering | A: one validation per config; B/C: per config×3 performance (VTP off) + at most one showcase per case |
| Recording surface | Keeps V3 ~282 fields / 20 metric classes (M01–M20); adds transfer/sync/profile/energy/missing etc. |
| Primary host | **4090 + local 64-core** (matches local consensus); external cards run COMMON on existing GPUs, no cross-vendor/multi-GPU expansion |

Synthetic checks (VALIDATION_REPORT): uniform 100, four-cycle 100, event 121, iteration 100, benchmark 51, industrial flow+heat formulas pass; **does not prove** writer is wired to the solver.

---

## 2. Per case: what to compute / curves / VTP (from doc 11 + case_cards)

| ID | Curve rule | VTP (representative only) | Notes |
|---|---|---|---|
| A1 | uniform100 | transient5 @ GPU FP32 L2 | Steady profile separate; accretion/deletion and mass balance |
| A2 | cycles100 (~4 cycles×~25 pts) | cycle8 | May densify after pilot dense-probe comparison |
| A3 | uniform100 (or iteration axis) | transient5 | Pick D4 or D7 |
| A4 | event100 (base 100 + event window +21) | event8 | **Forbidden** to interpolate sparse points for peaks |
| A5 | cycles100 | cycle8 | V4 still in main matrix; locally was deferred |
| B1 | iterations100 | iterations8 @ L3 showcase | Fixed iterations vs time-to-same-mass reported separately |
| B2 | window51 (benchmark) | evolution8 @ showcase | Performance: VTP off |
| B3 | window51 | cycle8 @ showcase | Same |
| C1–C3 | industrial51 / showcase period 100 | industrial8 | V4 still main line; industrial locally on other branch |

Performance side unified: timing **memory cumulative, write once at end**; telemetry **1 s**; expensive neighbors start/mid/end only.

---

## 3. Relation to local conventions

| Local (03/01) | V4 | Recommendation |
|---|---|---|
| GPU 1 only | Not written | **Keep forcing** `CUDA_VISIBLE_DEVICES=1` |
| Assistant does not run; user + tmux | V4 assumes Cursor can run queue | **Keep local execution rights**; commands follow V4 wording |
| Cases under `extra_source_and_tests/.../gpu_paper_*` | Still lists original tests paths as candidates | **Copy then wire V4 writer/sampling**; do not run originals |
| Results under `docs/gpu_paper_discussion/results/` | Generic run dirs | Keep local archive paths; file set per V4 templates |
| C group other branch | V4 includes full C | **This branch does not run C**; contract/templates may reserve |
| A5 deferred on main line | V4 includes A5 | **Still deferred**; keep in matrix but do not pull ahead of main line |
| B1 geometry later | Same as V4 | Unchanged |
| Local `04_SAMPLING_POLICY` | Coarse defaults | **Frequencies per V4 docs 11/12/case cards** |

Conflict priority (V4 states): **11 / 12 / case_cards > old 06/07 narrative**; local ops per **03_RUN_CONVENTIONS**.

---

## 4. Enough for the paper + run strategy (corrected 2026-11-03)

V4 sampling and field surface **enough for the paper**. Run strategy aligned with user (see `06_PRE_RUN_INSTRUMENTATION_GATE.md`):

1. **Before the first formal case**, recording stack (~282-field tables/writer/state machine) and physics observers as complete as possible — goal **avoid re-runs from missing instrumentation**.  
2. Quantities that may not be collectable (tools/permissions): agree **attempt path + missing policy** before runs; if not collected, record missing; **do not** change spec afterward.  
3. Sampling frequency and VTP: **per V4**.  
4. **Cylinder + flexible tail FSI2 deferred**; industrial three cases on other branch.  
5. ~~“Run cases first then add fields in phases”~~ **void** — conflicts with no-rerun goal.

---

## 5. Aligned / still to confirm

- [x] Frequency and VTP: V4  
- [x] Pre-run instrumentation skeleton + physics stats one-shot; tooling unified missing policy  
- [x] FSI2 deferred; industrial other branch  
- [ ] External card list (3090 / 2080S / H20 etc.) confirm on site  
- [ ] Next: common instrumentation + preflight, then wire first case (2D Poiseuille); commands still user-executed  