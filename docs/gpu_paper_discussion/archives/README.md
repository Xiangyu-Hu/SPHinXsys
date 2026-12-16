# Local SSH download bundle (no duplicate large files in git)

Server path (pack date 2026-11-09):

```
/home/yongchuan/SPHinXsys-gpu-paper/docs/gpu_paper_discussion/archives/C1_gearbox_2026-11-09.tgz
```

Contents: `results/C1_gearbox` (reload + GPU×3 runs + handoff MD) + C1 logs + `run_c1*.sh`.

```bash
scp user@sphinxsys-ml:/home/yongchuan/SPHinXsys-gpu-paper/docs/gpu_paper_discussion/archives/C1_gearbox_2026-11-09.tgz .
```

On Git, the same directory tree on branch `paper/sycl-gpu-benchmarks` is authoritative.