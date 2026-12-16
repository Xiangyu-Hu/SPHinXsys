# Pre-run gate: instrumentation stack ready in one shot (avoid re-runs)

Date: 2026-11-03  
Authoritative sampling/fields: V4 (`11` / `12` / case cards / templates / parameter_dictionary)  
Local ops: `03_RUN_CONVENTIONS.md` (GPU1, user execution, gpu_paper copies, result archive, tmux)

## Principles (aligned)

1. **Before formal paper runs start**, wire the full V4 recording surface (~282-field CSV/JSON/manifest stack) with unified definitions.  
2. The first formal case should produce **data ready for the paper pipeline**, not “run once then add instrumentation”.  
3. Physics probes / balances / step counts etc. **observers must be installed beforehand**; a miss voids the whole trajectory and forces re-run — highest priority.  
4. Quantities that may not be collectable (external tools, permissions, hardware) — **agree before runs**:  
   - Attempt path (commands, tools, representative short window if any)  
   - `measurement_status` / `missing_reason` when not collected  
   - **Do not** invent missing policy after the fact or fill unknowns with `0`.  
5. **Cylinder + flexible tail FSI2 (former A5) deferred**; industrial three cases on other branch. Remaining cases share the same instrumentation skeleton.

“Ready in one shot” ≠ every hardware counter must have real numbers on the first case;  
“Ready in one shot” = **writers, headers, state machine, missing rules, physics observers, preflight all in place before runs**; formal runs only fill values or missing, no instrumentation structure changes.

---

## Work packages required before runs

### P0 — Common recording skeleton (all cases)

- [ ] Per V4 `templates/`, implement/align all formal output files and column names (at least: manifest, run_summary, stage_timing, step_stats, body_stats, diagnostics, probes, telemetry, throughput, transfer_timing, sync_timing, memory_stats, missing_metrics, run_aggregate as applicable).  
- [ ] Unified `measurement_status` enum: `measured` / `derived` / `estimated` / `unsupported` / `not_applicable` / `permission_denied` / `not_collected`.  
- [ ] `missing_metrics.csv`: field, status, reason, tool error evidence, remediation; **forbidden to use 0 for not measured**.  
- [ ] Timing ledger: `wall_solver`, init/prewindow/output boundaries, mutually exclusive stages, no double-counting transfer/wait (V4 `06`).  
- [ ] preflight (V4 `13`): missing required fields or header mismatch → **no formal long run**.  
- [ ] runner: validate / benchmark / showcase / profile modes separated; benchmark **VTP off**; showcase separate run_id.  
- [ ] Local: `CUDA_VISIBLE_DEVICES=1`, tmux `gp_*`, archive to `docs/gpu_paper_discussion/results/`.

### P0 — Physics observers (per case, green before that case’s first formal run)

For each case in this branch, before **that case’s first formal run** (common library first, then per-case wiring):

| Case (full name) | Required physics stats (summary) | V4 curve / representative field |
|---|---|---|
| 2D mixed Poiseuille | Center velocity, flow rate, pressure drop, mass balance, N(t), final profile | uniform100 / L2 GPU: transient5 |
| 2D oscillating beam | Tail displacement/velocity, energy, steps/dt | cycles100 / cycle8 |
| Window heat transfer (D4 or D7) | Probe temperature, inner/outer heat flux, residual/thermal balance | uniform100 / transient5 |
| 2D two-phase dam break | Pressure probes, water level/front, peaks and arrival times, phase mass, mechanical energy | event100 / event8 |
| 3D complex geometry particle gen/relaxation | Residual curve, mass-target events, start/mid/end mass stats | iterations100 / iterations8 |
| 3D dam break performance | Window minimum diagnostics 51 pts; showcase full curve+fields | window51 / evolution8 |
| 3D twisting column performance | End motion, energy, relation rebuild counts, etc. | window51 / cycle8 |
| Cylinder + flexible tail FSI2 | (deferred) tail trajectory, loads, substep guards, etc. | cycles100 / cycle8 |
| Industrial gearbox / stirring / heated slosh tank | (other branch) per V4 industrial rules | industrial51 / industrial8 |

Per case also: true probe coordinates and units, writer field mapping, absolute-time JSON after `freeze_output_schedule`, `requested_time`/`actual_time`.

### P1 — Tooling metrics that may fail — unified before any formal case

Before **any** formal case, write a Tooling Attempt Policy (e.g. `results/_registry/tooling_attempt_policy.csv`):

| Category | Planned attempt | On failure, uniform fill |
|---|---|---|
| GPU kernel profile (occupancy, registers, cache, bandwidth, etc.) | B2/B3 representative short window only; log commands and raw report paths | `unsupported` / `permission_denied` + error log excerpt |
| Transfer / sync breakdown | measured if available from waits/queues; else short-window attempt | missing_reason; does not block main wall_solver |
| Power / temp / clock / utilization | External 1 s sampling (local GPU1) | If coverage insufficient, document; no fake peak claims |
| GPU/CPU integrated energy | derived only if power sampling valid | else `not_collected` / `not_applicable` |
| Roofline / ablations | only with switches and trustworthy counters | else `not_applicable`; do not invent solver changes |

Principle: **structure first, values may be empty, reason required**; mid-run must not change column names or add required physics columns.

### P2 — Short acceptance runs (still not formal paper points)

Before gate opens, **short window / coarse tier** checks (user-executed commands):

- [ ] Each mode writes full headers + ≥2 physical sample points (empty binding must not pass).  
- [ ] VTP switches correct per mode; representative trajectory frame count and storage estimate printed.  
- [ ] Timing on/off paired short window (B2/B3 representative) logs instrumentation overhead ratio.  
- [ ] Tooling metrics attempted once per table above; first `missing_metrics` sample (may be from short test).  
- [ ] After pass, first formal validate/benchmark for that case may start.

---

## Case order on this branch (full names)

1. Common skeleton + tooling missing policy (P0/P1) ready  
2. 2D Poiseuille → 2D oscillating beam → window heat transfer → 2D two-phase dam break  
3. 3D dam break performance, 3D twisting column performance (incl. group / CPU threads)  
4. 3D complex geometry particle gen/relaxation (after you provide geometry)  
5. **Deferred**: cylinder + flexible tail FSI2  
6. **Other branch**: industrial gearbox, industrial stirring, two-phase heated slosh tank  

---

## Correction vs earlier “phased” wording

Earlier “wire main performance first then add 282 fields” **does not match** the no-rerun goal — superseded.  
Correct wording:

- **Before runs**: recording stack, physics observers, missing policy, preflight **all ready**;  
- **After runs**: only run points and archive; tooling gaps → missing, **no** physics column definition changes;  
- If a physics quantity was missed after runs → that config must re-run and bump `experiment_revision`.