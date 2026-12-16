# A5 cylinder + flexible tail plate FSI2 — run log

Last updated: 2026-11-18 (R5 M2: TBB + `build_*_r5` runner added; see `review_R5_20261113/15_M2_A5_PROGRESS.md`)

## R5 M2 status

- Legacy `*_share01` usable as control, **not** cleared for this revision; re-runs use `m2*` + newly published shared Reload.  
- Official baseline: **shared Reload**, no `ALIGN=1` (fixed dt / sort-off diagnostics only).  
- **L1**: `m2share01` published; `m2gate`/`m2lead` GPU+CPU t64 PASS; tip moves.  
- **L2**: `m2share01` + `m2r01` GPU+CPU PASS; 175–200 half-amp≈0.80/0.78; VTP archived.  
- **L3**: `m2share01` + `m2r01` GPU+CPU PASS; 175–200 half-amp≈0.910/0.907.  
- Draft: `releases/A5_R5_M2_HOST_DRAFT.md`. **A1–A5 M2 complete.**

## Conventions (Duration V2)

| Item | Value |
|---|---|
| End time | **End_Time=200**; smoke uses short T |
| Resolution | D/dp: L1=10, L2=20, L3=40 |
| API | **SPHSolver + FSI CK** |
| Insert particles | **relax → `./reload/Reload.xml` → Reload** (aligned with classic FSI2) |
| Boundary | **emitter + disposer** (replaces periodic+sponge) |
| Solid damping | **No** `StructureNumericalDamping` |
| VTP | validate + GPU L2 |
| GPU | `CUDA_VISIBLE_DEVICES=1` |

## Workflow

```bash
# 1) Relax (once per resolution / per build directory)
bash .../scripts/run_a5.sh L1 gpu_fp32 relax

# 2) Short test / official (script auto-relaxes if Reload.xml missing)
bash .../scripts/run_a5.sh L1 gpu_fp32 smoke
```

Environment: `GPU_PAPER_RELAX=1`, `GPU_PAPER_RELOAD=1` (default 1 for smoke/validate); or `--relax` / `--reload`.

Changing `D/dp` or CPU/GPU build directory requires **re-relax** (reload bound to resolution).

## Important differences vs classic `test_2d_fsi2`
- Channel periodic → emitter/disposer
- Density: `CompressionSummation` + `DensityRegularization`
- Official amplitude/frequency must be validated in **175–200** window before reporting

## Status

| run_id | EXIT | Notes |
|---|---:|---|
| A5_L1_gpu_fp32_relax_r01 | 0 | Reload.xml OK |
| A5_L1_gpu_fp32_smoke_r01 (first) | 1 | Indicator null pointer; fixed |
| A5_L1_gpu_fp32_smoke_r01 (fixed, ≈03:47) | **0** | T→2.002; wall≈0.31 s; tip moves slightly; N_water≈5.1k→5.4k; `insert_reload=1` |
| A5_L1_gpu_fp32_smoke_r02 | **0** | Reproducible; wall≈0.31 s; `status=ok` |
| build cpu_fp32 / cpu_fp64 | **0** | Rebuild passed |
| A5_L1_*_relax_r01 (gpu/c32/c64) | **0** | Reload.xml on all three |
| A5_L1_gpu_fp32_smoke_r03 | **0** | t=2.002; wall≈0.31 s |
| A5_L1_cpu_fp32_smoke_r01 | **0** | t=2.002; wall≈0.22 s |
| A5_L1_cpu_fp64_smoke_r01 | **0** | t=2.002; wall≈0.21 s |
| A5_L1_gpu_fp32_validate_ck01 | **0** | T→200.002; wall≈42.1 s; `status=ok`; tip=0 glitches |
| A5_L1_cpu_fp32_validate_ck01 | **0** | T→200.003; wall≈38.8 s; `status=ok`; tip=0 glitches |
| A5_L1_cpu_fp64_validate_ck01 | **0** | T→200.005; wall≈41.1 s; `status=ok`; tip=0 glitches |
| A5_L1_gpu_fp32_validate_ck02 | **0** | T→200.006; wall≈41.7 s; `tip_reject=0` |
| A5_L1_cpu_fp32_validate_ck02 | **0** | T→200.004; wall≈38.9 s; `tip_reject=0` |
| A5_L1_cpu_fp64_validate_ck02 | **0** | T→200.006; wall≈40.7 s; `tip_reject=0` |

## Tip probe fix (2026-11-06)

Root cause: sampling rebuilt Lagrangian observer contacts + current Position CLL → empty neighborhood → `(0,0)`. Fixed: no neighborhood rebuild + `getObservedQuantity()` + reject near-zero.

**ck02 verification: all backends `tip_reject=0`, `tip_y==0` count=0, glitches removed.**

## L1 physics consistency (ck02, T=200)

**Clean probes, but GPU/CPU trajectories still not pointwise identical.**

| Item | Observation |
|---|---|
| Full run | All `EXIT:0`, `N_insert=596`, `N_water≈5.03k–5.06k` |
| 175–200 half-peak amplitude | gpu≈0.214 / c32≈0.207 / c64≈0.119 |
| 175–200 correlation | gpu–c32 ≈ **−0.94** (near anti-phase); gpu–c64 ≈ −0.33 |
| IC | Separate `Reload.xml` per backend; L1 VIV drifts phase easily |

Next: shared Reload comparison, or raise L2; GPU≈CPU32 amplitude order OK for coarse check, not pointwise equivalence.

## Alignment workflow (shared Reload)

Per-backend relax `Reload.xml` sha256 differ → phase drifts. To align:

1. GPU L1 relax and publish to `shared_reload/L1/Reload.xml`
2. All validate runs `GPU_PAPER_SHARED_RELOAD=1` (script copies into each `bin/reload/`)
3. Prioritize **gpu_fp32 ↔ cpu_fp32** (same precision); cpu_fp64 reference only

```bash
env RUN_SUFFIX=share01 GPU_PAPER_PUBLISH_SHARED_RELOAD=1 \
  bash .../run_a5.sh L1 gpu_fp32 relax
env RUN_SUFFIX=share01 GPU_PAPER_SHARED_RELOAD=1 \
  bash .../run_a5.sh L1 gpu_fp32 validate
```

## L1 alignment results (share01, same Reload sha256=`066e6d…`)

| run_id | EXIT | wall | tip_reject |
|---|---:|---:|---:|
| A5_L1_gpu_fp32_validate_share01 | 0 | 41.7 | 0 |
| A5_L1_cpu_fp32_validate_share01 | 0 | 38.7 | 0 |
| A5_L1_cpu_fp64_validate_share01 | 0 | 41.6 | 0 |

vs ck02 (separate Reload):

| Metric (gpu↔c32) | ck02 | share01 |
|---|---:|---:|
| t=0 tip_disp_y | mismatch | **exact match** `1.3804e-4` |
| corr [0,20] | 0.21 | **0.87** |
| corr [175,200] | **−0.94** (anti-phase) | **+0.66** |
| late rms \|Δ\| | 0.257 | **0.093** |

**Conclusion:** Shared Reload aligns GPU↔CPU32 clearly (early sync, late window in phase); still not pointwise (mid-window drift, L1+FP chaos). CPU64 amplitude high, reference only. Next: L2 shared, or short window T≤20 for strict alignment acceptance.

## Alignment hardening (align)

`share01` shows **t≈3.5 tip still aligned, but N_water already differs ~10** (emitter/disposer FP-sensitive), then tip diverges.

Code adds:
- `GPU_PAPER_DISABLE_PARTICLE_SORT=1`
- `GPU_PAPER_FIXED_ACOUSTIC_DT=0.003` (same timestep both ends)
- Script `GPU_PAPER_ALIGN=1` → auto shared Reload + above; CPU default `OMP_NUM_THREADS=1`

After rebuild, run `RUN_SUFFIX=align01` + `GPU_PAPER_ALIGN=1` validate (reuse `shared_reload/L1`, usually no re-relax).

### align01 results (vs share01)

All `EXIT:0`, `tip_reject=0`, same Reload; `DISABLE_SORT=1`, `FIXED_ACOUSTIC_DT=0.003`.

| Metric (gpu↔c32) | share01 | align01 |
|---|---:|---:|
| corr [0,20] | **0.87** | −0.05 |
| corr [175,200] | **+0.66** | −0.51 |
| late rms \|Δ\| | **0.093** | 0.74 |
| late half-peak gpu/c32/c64 | 0.18/0.13/0.28 | **0.63/0.64/0.61** (amps closer but larger vibration) |

**Conclusion:** Fixed dt=0.003 + sort off **did not improve trajectory alignment**, early correlation collapsed; three-end amplitudes closer but oscillation stronger, fixed step likely too large. Keep **share01 (shared Reload only) as best alignment baseline**; do not use align knobs in official narrative by default.

### align02 (dt=0.001)

All `EXIT:0`; wall≈82/101/110 s. vs share01:

| Metric (gpu↔c32) | share01 | align02 |
|---|---:|---:|
| corr [0,20] | **0.87** | −0.78 |
| corr [175,200] | **+0.66** | −0.47 |
| late half-peak | 0.18/0.13/0.28 | 0.61/0.62/0.63 (amps aligned but large) |
| early ΔN_water | ~10–20 | **smaller** (~1–7) |

N_water closer, tip trajectories still out of sync. **Fixed-dt path retired**; alignment baseline remains share01.

## Local wrap-up: L2 / L3 (in progress)

Official narrative uses **shared Reload** (same strategy as L1 `share01`); skip align fixed dt. Order: GPU relax+publish → GPU smoke → three-end validate(share).

```bash
A5=/home/yongchuan/SPHinXsys-gpu-paper/docs/gpu_paper_discussion/scripts/run_a5.sh
# —— L2 ——
env RUN_SUFFIX=share01 GPU_PAPER_PUBLISH_SHARED_RELOAD=1 bash $A5 L2 gpu_fp32 relax
env RUN_SUFFIX=r01 bash $A5 L2 gpu_fp32 smoke
env RUN_SUFFIX=share01 GPU_PAPER_SHARED_RELOAD=1 bash $A5 L2 gpu_fp32 validate
env RUN_SUFFIX=share01 GPU_PAPER_SHARED_RELOAD=1 bash $A5 L2 cpu_fp32 validate
env RUN_SUFFIX=share01 GPU_PAPER_SHARED_RELOAD=1 bash $A5 L2 cpu_fp64 validate
# —— L3 (after L2 done) ——
env RUN_SUFFIX=share01 GPU_PAPER_PUBLISH_SHARED_RELOAD=1 bash $A5 L3 gpu_fp32 relax
env RUN_SUFFIX=r01 bash $A5 L3 gpu_fp32 smoke
env RUN_SUFFIX=share01 GPU_PAPER_SHARED_RELOAD=1 bash $A5 L3 gpu_fp32 validate
env RUN_SUFFIX=share01 GPU_PAPER_SHARED_RELOAD=1 bash $A5 L3 cpu_fp32 validate
env RUN_SUFFIX=share01 GPU_PAPER_SHARED_RELOAD=1 bash $A5 L3 cpu_fp64 validate
```

| Level | Status |
|---|---|
| L1 share01 | **ok** |
| L2 share01 | **ok** |
| L3 share01 | **ok** (below) |

### L2 results (share01, D/dp=20)

| run_id | EXIT | wall_solver | Notes |
|---|---:|---:|---|
| A5_L2_gpu_fp32_relax_share01 | 0 | — | published `shared_reload/L2` sha256=`713131cb…` |
| A5_L2_gpu_fp32_smoke_r01 | 0 | 0.67 s | T→2.00 |
| A5_L2_gpu_fp32_validate_share01 | 0 | 85.5 s | T→200; tip_reject=0 |
| A5_L2_cpu_fp32_validate_share01 | 0 | 113 s | T→200; tip_reject=0 |
| A5_L2_cpu_fp64_validate_share01 | 0 | 127 s | T→200; tip_reject=0 |

gpu↔c32: `t=0` tip close (≈2.46e-4); late half-peaks close (≈0.81/0.80), but corr [175,200]≈**−0.79** (phase drift, same scale as L1). Full run and amplitudes comparable; no pointwise equivalence claim.

### L3 results (share01, D/dp=40)

| run_id | EXIT | wall_solver | Notes |
|---|---:|---:|---|
| A5_L3_gpu_fp32_relax_share01 | 0 | — | published `shared_reload/L3` sha256=`8f127b5c…` |
| A5_L3_gpu_fp32_smoke_r01 | 0 | 1.41 s | T→2.00 |
| A5_L3_gpu_fp32_validate_share01 | 0 | 191 s | T→200; tip_reject=0 |
| A5_L3_cpu_fp32_validate_share01 | 0 | 421 s | T→200; tip_reject=0 |
| A5_L3_cpu_fp64_validate_share01 | 0 | 520 s | T→200; tip_reject=0 |

gpu↔c32: `t=0` tip match (≈−9.3e-5); late half-peaks ≈0.90/0.91, corr [175,200]≈**+0.76** (much better than L2). GPU vs CPU32 ≈ **2.2×**.

| Level | GPU | CPU32 | CPU64 | GPU/CPU32 |
|---|---|---|---|---|
| L1 | 41.7 s | 38.7 s | 41.5 s | 0.93× |
| L2 | 85.5 s | 113 s | 127 s | 1.32× |
| L3 | 191 s | 421 s | 520 s | **2.20×** |