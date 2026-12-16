# Duration and physical outputs — V2 alignment notes

Source: `GPU_PAPER_CASE_DURATION_AND_PHYSICAL_OUTPUTS_V2_2026-11-03.md`  
Date: 2026-11-03

## Authority hierarchy (aligned)

1. **Physical duration / required physical quantities / time sampling / representative VTP times** → this V2 duration table  
2. **Build, performance timing ledger, 282 fields, device split, missing policy** → still V4  
3. **Local operations** (GPU1, user execution, `gpu_paper` copies, tmux, result archiving) → `03_RUN_CONVENTIONS.md`

## Full end time per case (for execution)

| Case (full name) | Full end | Notes |
|---|---|---|
| 2D mixed Poiseuille | **4 s** | Source default 2 s; 4 s is more conservative for steady state; check steady state at 3–4 s |
| 2D oscillating beam | **2 s** | Separate 100-point amplitude/frequency window at 0.8–1.9 s |
| Window heat transfer D4/D7 | **0.02 pseudo-time** first | Not real seconds; extend to 0.04/0.08 if not converged, then freeze a common end |
| 2D two-phase dam break | **tau=10** (current H=g=1 → code 10) | Geometry not fully literature-matched; align config before quantitative external comparison |
| Cylinder + flexible tail FSI2 | **t\*=200** | **Deferred**; amplitude/frequency window 175–200 |
| Complex-geometry particle relaxation | **1000 iterations** (starting point) | Not physical seconds; mass target frozen separately |
| 3D dam break | **code 10** | Formal performance window also 0–10, ×3 |
| 3D twisting column | **0.5 s** | Performance window same; nu=0.45 differs from some papers — must declare |
| Industrial three cases | Local config not verified | **Separate branch**; do not guess seconds |

## Corrections vs our prior local actions

- Generated `A1_validate_T2_bound.json` (T=2) is **void as formal binding**; formal A1 is **T=4**, VTP six frames `0.2/0.5/1/2/3/4`.  
- A1 probes: 0–4 s **uniform100**; also store spatial profiles at **3 s and 4 s** for steady-state check.  
- Inlet/outlet cumulative mass flux may still be missing, but N(t), Q, profiles, and pressure drop (prescribed BC) are required.  

## Release reminders (stated in table; must follow)

- End time in the table ≠ case passed; A1 steady state, A3 convergence, A5 periodicity, A4 setup match all need numerical acceptance.  
- Same case must not use different truncated segments per backend; changing the window requires bumping `experiment_revision` and re-running paired runs.  