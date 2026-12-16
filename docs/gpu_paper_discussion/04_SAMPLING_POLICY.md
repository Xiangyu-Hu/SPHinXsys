# Data recording frequency policy (paper sufficiency)

Date: 2026-11-03  
Question: How densely should each data type be recorded? Is the V2 default enough for a GPU paper?  
Bottom line: **Performance main tables do not rely on high-density time series; A-group physical curves need sufficiently dense probes. V2 direction is enough, but concrete Hz/Δt must be frozen per case before formal runs — this file gives defaults; after pilot runs, tune and bump revision.**

---

## 1. By data type: what, how dense, is it enough?

| Data type | V2 wording | Default on this branch | Paper use | Enough? |
|---|---|---|---|---|
| **wall_solver / stage timing** | Fixed physical window summary; stages mutually exclusive cumulative | **One summary per run** (sync once at window start/end); stages are cumulative wall time, not per-step curves | Speedup, bottleneck pie charts, scaling | **Yes** (GPU paper core) |
| **step_stats** | Block summary, not every step to disk | One row per **N_outer blocks** or per **Δt_phys≈0.01–0.05×window** (dt min/mean/max, per-level step increments) | Appendix/methods: adaptive stepping, work accounting | **Yes**; do not write every step |
| **body_stats / neighbor count** | Sample times; high cost not every step host round-trip | **5–11 physical times** in window (start, mid, end); MNIPS from sampled neighbors × steps | Scale table, MNIPS definition | **Yes**; too dense pollutes benchmark |
| **telemetry (VRAM/power/temp/utilization)** | External sample ~**1 s** wall clock | **1.0 s**; windows \<10 s may use **0.2–0.5 s** | Peak VRAM, throttling, resource table | **Yes**; sub-second unless short window |
| **A-group probes (physics validation)** | fixed sample schedule, no Hz given | See §2 (physical time) | Curve plots, frequency/amplitude, vs reference | **Critical**: must support plotting and FFT/period stats |
| **B-group minimum diagnostics** | Summary level | Same tier as body_stats, or one full summary at window end + one at mid | Prove same physics, not a new validation chapter | **Yes** (performance chapter) |
| **C-group minimum diagnostics** | **Low frequency** | Separate branch; suggest every **0.05–0.1×window** or **4–10 points** per revolution/slosh cycle | Cross-hardware consistency check | Enough for industrial chapter; not full physics paper |
| **Field output / interface frames** | validate / showcase | validate: **sparse representative frames** (A4/A5 etc. 6–20); benchmark: **0 or 1 frame**; showcase separate | Figures, not main tables | Enough for figures; do not write VTK at high rate in benchmark |
| **Performance repeats** | Same config ×3 | 3 runs → median/min/max | Error bars in reports | **Yes** (time repeats, not physical samples) |

Point: GPU paper main figures are **scaling / speedup / stage / memory / group** — **a few scalars per configuration**, not a high-rate oscilloscope. Physical correctness chapter needs **time series**.

---

## 2. A-group physical probe defaults (physical time)

Principle: sample interval should resolve the fastest dynamics of interest and stabilize post-processing (FFT, peak arrival); **CPU and GPU must share the same physical time table** (or same Δt_sample); do not align phase with DTW.

| Case | Quantities of interest | Suggested probe Δt (physical) | Extra output | Notes |
|---|---|---|---|---|
| **A1** Poiseuille | u_center(t), Q(t), mass balance; final u(y) | Transient Δt ≈ **0.01–0.02 T\***; near steady **0.05 T\***; profile **1–3 times** at planned steady times only | Inlet/outlet cumulative mass each probe time | T\* = characteristic advection/viscous time; steady state need not be every step |
| **A2** beam | Tail x/y(t), energy | ≥ **20–40 points / vibration period** (typically ≥32 per period) | Enough stable periods before freq/amp stats | ~1% frequency error target needs enough points per period |
| **A3** window frame | Probe T, heat flux, residual | Pseudo-time/advance: every **N_iter** (e.g. 10–50) or one point per residual decade; densify near steady | Final profile + inner/outer heat flux | Compares steady state and convergence, not high-frequency thermal waves |
| **A4** two-phase dam break | p(t), front, mass | Pressure probes dense enough for peak rise (**≤ 0.001–0.005** nondim time, or peak per acoustic-step block) | 8–15 interface frames uniform/key times | **Peak arrival time** sensitive to sampling; prefer slightly dense |
| **A5** FSI2 (deferred) | Tail trajectory, loads | Same as A2: ≥ **20–40 points / period**; stats on stable segment | Few representative deformation frames | Compare freq/amplitude to literature |

Field files (VTK etc.): sparse in validate mode; **do not** dump every-step particle fields for the paper — slows runs, fills disk, benchmark not comparable.

---

## 3. B-group performance runs: default “sparse diagnostics + dense timing accumulation”

| Mode | Physics/diagnostics to disk | Timing |
|---|---|---|
| **benchmark** (main speedup) | Minimum diagnostics: start, mid, end or fixed 5 points; **no** high-rate VTK | Window wall_solver + stage cumulative; I/O counted separately or off |
| **profile** (one representative scale) | Same as benchmark or slightly more | May add sync segments, **mark overhead**, not in main speedup |
| **validate** (B group usually not full suite) | If quality curve needed: B1 residual every 50–100 relax steps; B2/B3 sparse probes | Do not mix with main table |

B1: at fixed iterations (e.g. 1000), residual/mass every **50** points; “iterations to threshold” as separate event time.

---

## 4. Mapping to paper writing: what’s missing?

| Common paper figure | Data source | Current policy |
|---|---|---|
| CPU/GPU speedup table | wall_solver ×3 | Enough |
| Weak/strong scaling (N vs time/MPPS) | Five-tier summary | Enough |
| Stage fraction stacked chart | stage_timing | Enough (mutually exclusive; no double parent+child) |
| Group size sensitivity | L3×{32,64,128,256}×3 | Enough |
| VRAM–N curve | peak_vram + telemetry | Enough (1 s usually catches peak; densify short windows) |
| Accuracy: profile/probe error table | A-group final state + reference | Enough |
| Accuracy: time history / freq-amplitude plots | A-group probes | **Enough if §2 density is implemented** |
| Power/utilization (optional) | telemetry 1 s | Enough as supplement, not required |
| Industrial torque/temperature long curves | C-group low-frequency diagnostics | Separate branch; consistency only, not full process paper |

**Must pilot and freeze before formal runs:**

1. Each A case **concrete Δt_sample / output time table** (in config and manifest `output_schedule`).  
2. A4 pressure peak: if sampling too sparse, arrival time error looks large — verify peak stability with a denser short test.  
3. Benchmark with accidental high-rate VTK dirties timing — modes must be separate.

**Deliberately not pursued (avoid over-collection):**

- Every-step particle fields, every-step full neighbor host round-trip  
- Turn C diagnostics into a new physics validation chapter  
- Sub-millisecond telemetry to “optimize kernels” (that’s profiler tooling)

---

## 5. Freeze checklist (before each case formal run)

- [ ] `output_schedule`: probe physical times or Δt, field frame list, units  
- [ ] validate vs benchmark schedules separate; same mode same schedule across devices  
- [ ] A2/A5: stable segment period count × points per period ≥ FFT/peak needs  
- [ ] A4: short test “dense vs formal sampling” peak/arrival difference acceptable  
- [ ] telemetry period in `run_manifest` (default 1.0 s)  
- [ ] Neighbor/MNIPS sample times and whether counted in wall_solver documented  

After pilot, if sampling density changes and affects comparability → bump `experiment_revision`; old runs do not mix into main tables.