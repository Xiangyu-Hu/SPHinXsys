# GPU paper experiment discussion area

This directory holds **local replanning, discussion conclusions, and execution progress** relative to the V2 device task pack.  
The original task pack remains at: `../GPU_PAPER_DEVICE_TASKS_V2_2026-11-02.zip`.

## File index

| File / directory | Purpose |
|---|---|
| [01_TEST_PLAN_V3.md](01_TEST_PLAN_V3.md) | Revised test plan (what to measure) |
| [02_PROGRESS.md](02_PROGRESS.md) | Execution progress, blockers |
| [03_RUN_CONVENTIONS.md](03_RUN_CONVENTIONS.md) | **Mandatory run conventions** (who runs, GPU, paths, tmux) |
| [04_SAMPLING_POLICY.md](04_SAMPLING_POLICY.md) | Early coarse sampling discussion (**frequencies per V4**) |
| [05_V4_REVIEW_NOTES.md](05_V4_REVIEW_NOTES.md) | V4 read-through notes and local alignment discussion |
| [06_PRE_RUN_INSTRUMENTATION_GATE.md](06_PRE_RUN_INSTRUMENTATION_GATE.md) | **Pre-run gate**: fields / observers / missing one-shot readiness |
| [07_USER_COMMANDS.md](07_USER_COMMANDS.md) | **Commands for you to run** (build / short tests / tmux) |
| [GPU_PAPER_CASE_DURATION_AND_PHYSICAL_OUTPUTS_V2_2026-11-03.md](GPU_PAPER_CASE_DURATION_AND_PHYSICAL_OUTPUTS_V2_2026-11-03.md) | **Authoritative table** for physical duration / monitoring / VTP |
| [08_DURATION_OUTPUTS_V2_ALIGNMENT.md](08_DURATION_OUTPUTS_V2_ALIGNMENT.md) | Alignment notes vs local execution |
| `GPU_PAPER_DEVICE_TASKS_V4_2026-11-03.zip` | Authoritative task pack (sampling / case cards / templates) |
| `results/` | Per-case archived data (authoritative copies) |
| `logs/` / `sessions/` | Long-run logs and tmux metadata |
| `scripts/check_runs.sh` | Check run status after reconnect |

## Current machine (default primary executor for this discussion)

- GPU: **GPU 1 only** — RTX 4090 (UUID `GPU-6d9732cb-5aed-bfad-6d66-736689de9900`); GPU 0 is often busy
- CPU: AMD Ryzen Threadripper PRO 5995WX, 64 physical cores / 128 logical threads
- Role: main development + on-machine CPU/GPU pairing; assistant supplies commands, **user executes**

## Key changes vs V2 (summary)

1. Main development and on-machine CPU/GPU pairing are done on this host; the 3090 server is unstable and demoted to optional cross-device checkpoint.
2. Industrial cases (C1/C2/C3) are not executed on this branch; use a separate branch.
3. A5 (FSI2 GPU port) is scheduled after the rest is complete.
4. B1 complex geometry: user provides STL/geometry assets when that case is reached.
5. Paper cases live only under `tests/extra_source_and_tests/.../test_*_gpu_paper_*`; do not repurpose original `tests` main cases as run points.
6. After runs, archive data under this directory `results/<CASE>/`; long runs use tmux `gp_*` + logs so disconnects can resume viewing.

Last updated: 2026-11-03.