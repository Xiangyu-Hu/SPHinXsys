# C1 industrial gearbox — cross-machine handoff

> **For Cursor / yourself on the next machine**: open this file to continue without replaying the whole thread.  
> Last updated: 2026-11-09 (host `sphinxsys-ml`, RTX 4090 GPU1, GPU FP32 ×3 complete)

---

## 1. One sentence: what we are doing

On **SPHinXsys SYCL GPU paper** industrial case group **C1**, use EinSIMO production reducer (gearbox oil churning + heat transfer) as a **reproducible performance benchmark**, compared with group A (2D validation) / group B (3D scale) in the same archive layout.

---

## 2. Why this case (goals)

| Question | Answer |
|---|---|
| Role of group C in paper | **Industrial scale / real geometry**, show SYCL-GPU path works beyond ideal benchmarks |
| Why EinSIMO gearbox | Real CAD, multibody + oil + thermal model; complements academic A/B |
| What we compare | **Same physics config**: GPU FP32 vs CPU FP32 (and later external COMMON); primary metric **solver wall time** (`wall_solver_s` / `timer_total`), **not** output/VTP time |
| What we do not compare | No L1–L3 resolution matrix (group C uses **one COMMON resolution** only); do not count relax or VTP write in performance |
| Physical end | Frozen **T = 1.05 s ≈ 100 shaft revolutions** (not 2.1 s narrative) |
| Contact factor | **Off by default** (`enable_contact_factor=0`): not computed or logged, avoids disturbing flow+heat path and timing |

---

## 3. Repos and branches (fixed)

| Role | Path (this host) | Remote | Branch | What goes in Git |
|---|---|---|---|---|
| **C1 case + handoff (primary push)** | `/home/yongchuan/SPHinXsys-EinSIMO-gearbox-paper` | `Xiangyu-Hu/SPHinXsys-EinSIMO` | `yongchuan/reducer` | case source + `docs/gpu_paper_c1/` |
| Paper A/B cases + discussion | `/home/yongchuan/SPHinXsys-gpu-paper` | `Xiangyu-Hu/SPHinXsys` | `paper/sycl-gpu-benchmarks` | cases + MD/scripts; **no** runs/reload |
| Compute results | Local only `docs/gpu_paper_discussion/results/*/runs` etc. | — | — | **Do not push**; SSH tarball download |

**Principle**: C1 **not moved into** gpu-paper to build/run; run in EinSIMO in place. Numerical results local only, parallel to A/B `results/`, **not in Git**.

On new machine:

1. clone / pull both branches  
2. Set env vars (§6) to local paths  
3. Build EinSIMO SYCL/CPU gearbox case  
4. Use archived `reload/dp0p0012/` or re-`relax`

---

## 4. Frozen configuration (must match)

See sibling `C1_FROZEN_CONFIG.json`. Summary:

| Item | Frozen value |
|---|---|
| `case_id` | **8** (nominal / R-M01) |
| `resolution` / dp | **0.0012** (sole COMMON; tag=`dp0p0012`) |
| `end_time` | **1.05** s (≈100 shaft3 rev) |
| `enable_contact_factor` | **0** |
| Thermal model | On (flow + heat; viscous dissipation / oil–solid / solid conduction / wall convection) |
| Solid particles | **Required** **relaxed reload** at this dp (Gear1/2/3 + Wall); **forbidden** coarse wrong-resolution particles |
| Oil particles | **Lattice** at runtime (not in reload archive) |
| relax timing | **Separate process**; **excluded** from paper `timer_total` |
| Performance repeats | benchmark **×3**, **median** `wall_solver_s` |
| VTP | Last 1 rev, every 0.25 rev one frame (4 quadrants); VTP wall time **excluded** from `timer_total`, still in output-related fields |
| Local GPU | `CUDA_VISIBLE_DEVICES=1` (4090; avoid busy GPU0) |

**Particle counts (official point, verify reload pairing)**

| body | N |
|---|---:|
| oil | 755762 |
| gear1 | **78348** |
| gear2 | 211206 |
| gear3 | 293676 |
| wall | 491304 |
| **total** | **1830296** |

If Gear1 ≈ 155 → **wrong**, old coarse mesh; must use `reload/dp0p0012/`.

---

## 5. Completed compute on this host (archive location)

> **Git policy**: remote gets **case source + record docs** only; `runs/`, `reload/*.xml`, logs **not in Git**, local / SSH tarball.

Root: `docs/gpu_paper_discussion/results/C1_gearbox/`

```
C1_gearbox/
├── C1_DEVICE_HANDOFF.md          ← this file
├── C1_FROZEN_CONFIG.json
├── NOTES.md
├── SUMMARY_TABLE.csv             ← GPU×3 summary
├── reload/dp0p0012/              ← solid reload (Gear*/Wall_rld.xml)
└── runs/
    ├── C1_case8_gpu_fp32_dp0p0012_benchmark_r01/
    ├── C1_case8_gpu_fp32_dp0p0012_benchmark_r02/
    └── C1_case8_gpu_fp32_dp0p0012_benchmark_r03/
```

Logs: `docs/gpu_paper_discussion/logs/gp_C1_case8_gpu_fp32_dp0p0012_benchmark_r0{1,2,3}.log`  
Matrix log: `.../logs/gp_C1_gpu_matrix.log`

### GPU FP32 ×3 (4090, dp=0.0012, T=1.05, CF=0)

| run | wall_solver_s | actual_t_end | EXIT |
|---|---:|---:|---|
| r01 | 26511.3 | 1.05 | 0 |
| r02 | 26477.2 | 1.05 | 0 |
| r03 | 26433.7 | 1.05 | 0 |
| **median** | **26477.2** | | |

Each run dir should have: `run_manifest.json`, `run_summary.csv`, `runtime_breakdown.csv`, `stage_timing.csv`, `reducer_thermal_history.csv`, `exit_status.json`, observer/gear action `.dat`, `selected_snapshot_times.txt`.

### Known gaps (new machine)

- `selected_snapshot_times.txt` lists last-rev 4 times, but **no `.vtp` in archive** (check write path / re-run showcase or fix archive glob).  
- **CPU FP32 ×3 not finished on this host** (`run_c1.sh cpu_fp32 ...` supported).  
- Do not treat `results/B1_stanford_bunny/` (~13G) as required pull; paper uses lean `B1_particle_relaxation`.

---

## 6. Run same config after machine change

### 6.1 Environment variables

```bash
export GPU_PAPER_ROOT=/path/to/SPHinXsys-gpu-paper          # this repo
export EINSIMO_ROOT=/path/to/SPHinXsys-EinSIMO-gearbox-paper
export CUDA_VISIBLE_DEVICES=1                              # adjust to free GPU
export RESOLUTION=0.0012
export CASE_ID=8
export ENABLE_CONTACT_FACTOR=0
```

Scripts read these (see `docs/gpu_paper_discussion/scripts/run_c1.sh`).

### 6.2 Dependencies

- Intel oneAPI (`source /opt/intel/oneapi/setvars.sh`; sets `BIN_DIR` to `bin64`, scripts use `C1_BIN_DIR`)
- CUDA device + built  
  `$EINSIMO_ROOT/build/tests/tests_extra/test_3d_gearbox_real_sycl/bin/test_3d_gearbox_real_sycl`  
  (CPU: `.../test_3d_gearbox_real_cpu/...`)
- EinSIMO branch with GPU-paper patches: `enable_contact_factor` gate, manifest fields, `GPU_PAPER_RUN_DIR` archive, VTP excluded from `timer_total`

### 6.3 Commands

```bash
cd "$GPU_PAPER_ROOT"

# (Optional) if this resolution has no solid reload yet:
RESOLUTION=0.0012 bash docs/gpu_paper_discussion/scripts/run_c1.sh gpu_fp32 relax

# GPU matrix: smoke → benchmark×3 (SKIP_SMOKE=1 ok)
SKIP_SMOKE=1 RESOLUTION=0.0012 \
  bash docs/gpu_paper_discussion/scripts/run_c1_gpu_matrix.sh
```

Single run:

```bash
RUN_SUFFIX=r01 bash docs/gpu_paper_discussion/scripts/run_c1.sh gpu_fp32 benchmark 1.05
RUN_SUFFIX=r01 bash docs/gpu_paper_discussion/scripts/run_c1.sh cpu_fp32 benchmark 1.05
```

### 6.4 Download archive from SSH host (without git LFS)

```bash
# On server (example)
cd /home/yongchuan/SPHinXsys-gpu-paper
tar -czf /tmp/C1_gearbox_archive.tgz \
  docs/gpu_paper_discussion/results/C1_gearbox \
  docs/gpu_paper_discussion/logs/gp_C1_* \
  docs/gpu_paper_discussion/scripts/run_c1.sh \
  docs/gpu_paper_discussion/scripts/run_c1_gpu_matrix.sh

# Local machine
scp user@host:/tmp/C1_gearbox_archive.tgz .
```

Git side: results live under `paper/sycl-gpu-benchmarks` `docs/gpu_paper_discussion/results/C1_gearbox/`.

---

## 7. Required records (paper / reproduction)

Each official run must keep:

1. **Identity**: `run_manifest.json` (case_id, dp, end_time, backend, device, particle_counts, CF, thermal switches, git/compiler)  
2. **Performance**: `run_summary.csv` `wall_solver_s` (primary); `runtime_breakdown.csv` / `stage_timing.csv`  
3. **Physics/thermal**: `reducer_thermal_history.csv`; observer temperature and gear action `.dat` (body state)  
4. **Exit**: `exit_status.json` + log tail `EXIT:0`  
5. **Snapshot plan**: `selected_snapshot_times.txt` (+ VTP when filled)  
6. **Matrix summary**: ×3 raw + **median** (`SUMMARY_TABLE.csv`)  
7. **reload fingerprint**: `reload/dp0p0012/README.txt` + particle counts match table above  

Cross-hardware compare: **same dp / T / CF / reload**; change device and backend only; **do not** compare output time as speed.

---

## 8. Short prompt for next Cursor (copyable)

```
Read first in SPHinXsys (branch paper/sycl-gpu-benchmarks):
docs/gpu_paper_discussion/results/C1_gearbox/C1_DEVICE_HANDOFF.md
and C1_FROZEN_CONFIG.json.

We are running GPU paper industrial case C1 (EinSIMO gearbox, case_id=8, dp=0.0012, T=1.05s,
contact factor off). Results archive under results/C1_gearbox, parallel to A/B.
Executable lives in EinSIMO repo yongchuan/reducer, run in place via
docs/gpu_paper_discussion/scripts/run_c1.sh.

This host GPU×3 done (median wall_solver≈26477s). Next per handoff: CPU×3
or external COMMON, and find VTP not archived from benchmark.
```

---

## 9. Related scripts and notes

| File | Purpose |
|---|---|
| `docs/gpu_paper_discussion/scripts/run_c1.sh` | relax / smoke / benchmark / showcase |
| `docs/gpu_paper_discussion/scripts/run_c1_gpu_matrix.sh` | GPU smoke + ×3 |
| `docs/gpu_paper_discussion/results/C1_gearbox/NOTES.md` | Short run notes |
| `docs/gpu_paper_discussion/02_PROGRESS.md` | Full paper progress |
| `docs/gpu_paper_discussion/03_RUN_CONVENTIONS.md` | General run conventions |