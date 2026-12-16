# A5 shared Reload (not in Git)

`L1|L2|L3/Reload.xml` is produced by **relax** for aligned initial state across backends; **do not commit to Git**.

Generate and publish example:

```bash
env RUN_SUFFIX=share01 GPU_PAPER_PUBLISH_SHARED_RELOAD=1 \
  bash docs/gpu_paper_discussion/scripts/run_a5.sh L2 gpu_fp32 relax
```

If missing, `run_a5.sh` auto-runs relax before smoke/validate.
See sibling `../NOTES.md`.