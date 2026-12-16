# GPU-paper A/B/C local result bundles (4090 server)

Host: sphinxsys-ml · Pack date: 2026-11-10

## Files

| Bundle | Contents | Recommendation |
|---|---|---|
| `GPU_PAPER_ABC_FULL_2026-11-10.tgz` | A1–A5 + B1–B4 + C1 **full** results (includes B1_stanford_bunny/runs ≈13G) + logs + scripts + handoff MD | Use for a complete archive |
| `GPU_PAPER_ABC_SLIM_2026-11-10.tgz` | Same, but **excludes** `B1_stanford_bunny/runs/` (still has B1 NOTES/STL) | For routine download; much smaller |

## Download example

```bash
scp user@HOST:/home/yongchuan/SPHinXsys-gpu-paper/docs/gpu_paper_discussion/archives/GPU_PAPER_ABC_SLIM_2026-11-10.tgz .
# or full bundle
scp user@HOST:/home/yongchuan/SPHinXsys-gpu-paper/docs/gpu_paper_discussion/archives/GPU_PAPER_ABC_FULL_2026-11-10.tgz .
```

After extract, root is a subset under `docs/gpu_paper_discussion/`.
C1 handoff: `results/C1_gearbox/C1_DEVICE_HANDOFF.md`.