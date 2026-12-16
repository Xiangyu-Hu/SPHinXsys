# C1 industrial gearbox (EinSIMO reducer) — run log

Last updated: 2026-11-09

> **For cross-machine handoff read first** [`C1_DEVICE_HANDOFF.md`](./C1_DEVICE_HANDOFF.md)  
> Frozen config: [`C1_FROZEN_CONFIG.json`](./C1_FROZEN_CONFIG.json) · Summary: [`SUMMARY_TABLE.csv`](./SUMMARY_TABLE.csv)

## Conventions

| Item | Value |
|---|---|
| Source repo | EinSIMO `yongchuan/reducer`; run in place |
| Case | `case_id=8`, default **dp=0.0012**, T=**1.05 s≈100 rev** |
| contact factor | **off** |
| **Particles** | **Solids must relax first** (Gear/Wall); store per resolution `reload/dp*/`; physics runs **reload**. Oil Lattice at runtime. |
| relax timing | **Separate process**, not in paper `timer_total` |
| VTP | Last revolution 4 quadrants; VTP wall time excluded from `timer_total` |
| Performance | ×3, take **median** `wall_solver_s` |

## Important: wrong reload used before

Previously `bin/reload` was **coarse dp≈0.008** particles (Gear1≈155), not matching case8/0.0012 official point (Gear1=78348).  
Replaced with matching **dp=0.0012** solid reload, archived at  
`results/C1_gearbox/reload/dp0p0012/`.

## Workflow

```bash
export GPU_PAPER_ROOT=/path/to/SPHinXsys-gpu-paper
export EINSIMO_ROOT=/path/to/SPHinXsys-EinSIMO-gearbox-paper
export CUDA_VISIBLE_DEVICES=1 RESOLUTION=0.0012

# 1) If this resolution has no relaxed particles yet:
bash $GPU_PAPER_ROOT/docs/gpu_paper_discussion/scripts/run_c1.sh gpu_fp32 relax

# 2) GPU matrix
SKIP_SMOKE=1 bash $GPU_PAPER_ROOT/docs/gpu_paper_discussion/scripts/run_c1_gpu_matrix.sh
```

## GPU matrix results (dp=0.0012, local 4090 GPU1)

| run_id | wall_solver_s | EXIT |
|---|---:|---|
| smoke | (path check, not performance) | — |
| benchmark r01 | 26511.3 | 0 |
| benchmark r02 | 26477.2 | 0 |
| benchmark r03 | 26433.7 | 0 |
| **median** | **26477.2** | |

## Status

| Item | Status |
|---|---|
| dp0p0012 reload archive | **ready** (Gear1/2/3/Wall match official point) |
| GPU FP32 ×3 | **complete** (2026-11-09) |
| VTP files in archive | **missing** (has `selected_snapshot_times.txt`, no `.vtp`) |
| CPU FP32 ×3 | **not run** |