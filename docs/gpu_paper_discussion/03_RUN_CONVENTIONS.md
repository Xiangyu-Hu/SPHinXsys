# Run and collaboration conventions (mandatory)

Date: 2026-11-03  
Applies to GPU paper testing in this repo (A/B group on this branch). Before violating any rule, update this document; do not silently bypass.

---

## 1. Who runs simulations

- **The assistant only edits code, writes config, and supplies complete copy-paste commands; it does not start formal or long-run cases on its own.**
- The user runs in a terminal; after execution, report key output paths or exit codes.
- Short-test commands are also sent to the user (unless the user explicitly says “you may run this short test” for that session).

---

## 2. GPU binding (dual 4090 on this machine)

| Item | Value |
|---|---|
| Device to use | **GPU 1** (not 0) |
| Model | NVIDIA GeForce RTX 4090 |
| UUID | `GPU-6d9732cb-5aed-bfad-6d66-736689de9900` |
| Reason | GPU 0 is often busy |

Every run command must include one of (prefer env var — simple and explicit):

```bash
export CUDA_VISIBLE_DEVICES=1
# or one line:
CUDA_VISIBLE_DEVICES=1 <your executable and arguments>
```

After start, logs should allow checking the actual device (print GPU name / UUID / SYCL device). If the run lands on GPU 0, void and rerun.

CPU-only accuracy/performance runs: **do not** expose both cards; all GPU-related processes use `CUDA_VISIBLE_DEVICES=1`.

---

## 3. Case source location (do not use original main `tests` cases as paper run points)

| Purpose | Path |
|---|---|
| Paper case root | `/home/yongchuan/SPHinXsys-gpu-paper/tests/extra_source_and_tests` |
| 2D | `.../2d_examples/test_2d_gpu_paper_<slug>/` |
| 3D | `.../3d_examples/test_3d_gpu_paper_<slug>/` |
| Shared experiment utilities (if needed) | new under `.../extra_src/`, names include `gpu_paper` |

Conventions:

1. **Copy** from `tests/` or `tests/tests_sycl/` into a standalone directory, then add paper recording/timing/output; **do not pile paper instrumentation onto original cases.**
2. Directory name, target name, and file headers mark: `GPU paper experiment (docs/gpu_paper_discussion)`.
3. CMake target name matches folder for single-target `ninja`/`make` builds.
4. Non-`gpu_paper` cases already under `extra_source_and_tests` are historical/other use; the paper matrix does not use them as final run points directly (may reference, but copy a `gpu_paper` variant).

Suggested naming:

| Plan ID | Folder name (proposed) |
|---|---|
| A1 | `test_2d_gpu_paper_a1_poiseuille` |
| A2 | `test_2d_gpu_paper_a2_oscillating_beam` |
| A3 | `test_2d_gpu_paper_a3_window_frame` |
| A4 | `test_2d_gpu_paper_a4_two_phase_dambreak` |
| A5 | `test_2d_gpu_paper_a5_fsi2` (deferred) |
| B1 | `test_3d_gpu_paper_b1_particle_relaxation` |
| B2 | `test_3d_gpu_paper_b2_dambreak` |
| B3 | `test_3d_gpu_paper_b3_twisting_column` |

---

## 4. Result archiving

After each run, archive that run directory (or agreed exports) to:

```text
/home/yongchuan/SPHinXsys-gpu-paper/docs/gpu_paper_discussion/results/<CASE_ID>/
```

Suggested layout:

```text
results/
  A1_poiseuille/
    runs/<run_id>/          # manifest, summary, logs, diagnostics…
    figures/                # post-processed plots
    NOTES.md                # case notes
  A2_oscillating_beam/
  ...
  _registry/
    run_registry.csv        # one row per run
sessions/
  <tmux_session>.meta.md    # session name, start command, log path
logs/
  <run_id>.stdout.log       # optional: duplicate or symlink vs logs in runs
```

Rules:

- **No overwrite**: new runs get new `run_id` subdirectories.
- Failures/interrupts still archive `exit_status` and logs.
- Build-dir output may remain; **`results/` under discussion is the authoritative copy for the paper.**
- Industrial C group results do not enter this branch’s tree (separate branch).

---

## 5. Disconnect-safe viewing: tmux + logs

This machine has `tmux`. Formal/long runs uniformly:

1. Fixed session names: `gp_<case>_<tag>`, e.g. `gp_a1_l1_gpu32`.
2. Logs also written to files (view without attach).
3. One line of metadata in `sessions/` (who started, command, log path, GPU).

### 5.1 Recommended start template (command shape for the user)

```bash
# ---- user runs: example template ----
CASE=A1
TAG=l1_gpu32
SESSION=gp_${CASE}_${TAG}
ROOT=/home/yongchuan/SPHinXsys-gpu-paper
LOGDIR=$ROOT/docs/gpu_paper_discussion/logs
RUNDIR=$ROOT/docs/gpu_paper_discussion/results/${CASE}_*/runs   # give actual absolute path
mkdir -p "$LOGDIR" "$RUNDIR_ACTUAL"

tmux new-session -d -s "$SESSION" "
  export CUDA_VISIBLE_DEVICES=1
  cd <build_or_case_workdir>
  <executable> <args> 2>&1 | tee $LOGDIR/${SESSION}.log
  echo EXIT:\$? | tee -a $LOGDIR/${SESSION}.log
"

# metadata (copy to sessions/${SESSION}.meta.md)
```

### 5.2 Status after reconnect

```bash
# list paper-related sessions
tmux ls | grep '^gp_'

# attach to view (read-only viewing is fine)
tmux attach -t gp_A1_l1_gpu32
# detach: Ctrl-b d

# tail log without attach
tail -n 80 /home/yongchuan/SPHinXsys-gpu-paper/docs/gpu_paper_discussion/logs/gp_A1_l1_gpu32.log

# whether GPU 1 is in use
nvidia-smi -i 1

# helper script
bash /home/yongchuan/SPHinXsys-gpu-paper/docs/gpu_paper_discussion/scripts/check_runs.sh
```

SSH disconnect **does not** kill tmux processes; after re-login use the commands above.

If the user prefers `screen`, still use `gp_*` session names, but default docs and assistant commands use **tmux**.

---

## 6. Checklist when the assistant delivers run commands

Each run instruction for the user should include:

1. `CUDA_VISIBLE_DEVICES=1`
2. Working directory (absolute path)
3. Executable and arguments
4. tmux session name
5. Log file absolute path
6. Expected results archive directory
7. How to confirm still running / finished (`tmux ls`, `tail`, `EXIT:` line)

---

## 7. Relation to plan documents

- What to measure: `01_TEST_PLAN_V3.md`
- Progress: `02_PROGRESS.md`
- How to run / where to put data: this document  
Original V2 data contract (timing fields, manifest) still applies; path and execution rights follow this document.