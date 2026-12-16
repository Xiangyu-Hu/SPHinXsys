# A/B/C VTP storage notes (local / SSH, not in Git)

Compute results (including VTP) are **not pushed to GitHub** per policy; they stay on this machine only:

`docs/gpu_paper_discussion/results/<CASE>/runs/<run_id>/`

## Current local inventory (2026-11-10)

| Series | VTP situation | Typical path |
|---|---|---|
| A1 / A2 / A3(D4) | **Few** validate/showcase archives | `.../runs/*/vtp/*.vtp` |
| A4 / A5 | **Almost no VTP in results**; some leftovers in `build_*/.../bin/output*` | Not unified into results |
| B1 | **Yes** (bunny particles, very large ~13G runs) | `results/B1_stanford_bunny/runs/*/particles/*.vtp` |
| B2 / B3 / B4 | **Formal benchmark VTP off by default** (`VTP=0` in `run_b*.sh`; GPU showcase only) | `runs/*/snapshots/` mostly empty |
| C1 | **No VTP files** (only `selected_snapshot_times.txt`) | GPU×3 not written / not archived under runs |

Download bundles: `archives/GPU_PAPER_ABC_{SLIM,FULL}_2026-11-10.tgz` include existing VTP under `results/` (FULL includes B1 bunny).

External-card B-series performance reproduction: **does not depend** on these VTPs; case source + `run_b*.sh` suffice.