# B1 Stanford bunny — complex-geometry conformal particle generation / relaxation

Last updated: 2026-11-18 (R5: B1 smoke prep; see `review_R5_20261113/05_USER_RUN_CARD_B1.md`)

## R5 status

- Legacy L1–L3 official points still in registry, **not directly this revision COMMON** (missing EXPECT_BACKEND / pinned TBB / validate gates).  
- `run_b1.sh` prefers `build_*_r5`; B1 source wired to `assertGpuPaperBackendIdentity` + `GPU_PAPER_NUM_THREADS`.  

### Smoke `m3gate01` (2026-11-18, tmux `gp_b1_gate` ended)

| run | N | wall_process | EXIT/VALIDATE |
|---|---:|---:|---|
| `B1_L1_gpu_fp32_smoke_m3gate01` | 100833 | ≈1.05 s | 0 / PASS |
| `B1_L2_gpu_fp32_smoke_m3gate01` | 806345 | ≈3.86 s | 0 / PASS |
| `B1_L1_cpu_fp32_smoke_t64_m3gate01` | 100833 | ≈1.68 s | 0 / PASS; tbb=64 |

Foreground terminal showed only ninja because compute finished in `-d` background session.

### Lead `m3lead01` (L2 I=1000, N=806345)

| run | wall_process | residual@1000 | EXIT/VALIDATE |
|---|---:|---:|---|
| `B1_L2_gpu_fp32_validate_m3lead01` | ≈8.87 s | 7.1e-6 | 0 / PASS |
| `B1_L2_cpu_fp32_validate_t64_m3lead01` | ≈52.1 s | 4.9e-6 | 0 / PASS; tbb=64 |

Same-level lead speedup ≈ **5.9×** (CPU/GPU). Ready for L2 official ×3.

### Official ×3 `r01–r03` (L2 I=1000)

| End | median wall | median solver | spread |
|---|---:|---:|---|
| GPU | **8.93 s** | 5.59 s | ≈0.6% |
| CPU t64 | **53.91 s** | 50.17 s | ≈4.0% |

Wall speedup ≈ **6.04×**; solver ≈ **8.98×**. All six runs EXIT:0 / VALIDATE:PASS.  
Release: `releases/B1_L2_R5_HOST_DRAFT.md`.

## Frozen geometry

| Item | Value |
|---|---|
| File | `StanfordBunny_fixed.stl` (also in case `data/`) |
| sha256 | `a1b1badb60b1739c90cf34c49d81f3ece36fcffba988330b72ad05664811812d` |
| Native AABB | ≈[-43.15,-33.43,0.88]–[43.15,33.43,83.75]; longest edge `stl_Lx≈86.297` |
| Scaling | `scaling = L_char / stl_Lx`, `L_char=1`; center translated to origin |
| Geometry mode | **STL solid unmodified**: `TriangleMeshShapeSTL` volume fill → LevelSet → Lattice conformal particles (**no Extrude / no corner trimming**) |

## Computational domain (recomputed for this bunny)

Scaled half-axes: `hx=0.5·L_char`, `hy=0.5·stl_Ly·scaling`, `hz=0.5·stl_Lz·scaling`.

```
domain = ±(half_extents + domain_pad)
domain_pad = 4·dp   # computational margin only (kernel support/level-set), geometry unchanged
```

L1 (`L_char/dp=80`, `dp=0.0125`) example: half-axes≈`(0.5, 0.387, 0.480)`, `domain_pad=0.05`, domain ~ `[-0.55,-0.437,-0.530]…[+0.55,+0.437,+0.530]`.
Legacy smoke `L_char/dp=20` (`B1_L1_gpu_fp32_smoke_r01*`) timing path only, **not shape QA**.

## Conventions (Duration V2)

| Item | Value |
|---|---|
| End point | **1000 relaxation iterations** (smoke default 100) |
| Resolution | `GPU_PAPER_DH_OVER_DP` = **L_char/dp**: **L1=80, L2=160, L3=320, L4=640, L5=1280** (legacy 20/40 ~1.6k/13k particles, bunny not resolved, deprecated; L1≈dp=0.0125, ~1e5 particles) |
| API | **SPHSolver CK** |
| Binary | `test_3d_gpu_paper_b1_particle_relaxation` |
| GPU | `CUDA_VISIBLE_DEVICES=1` |
| VTP | **Final particles required at end**; archive to `runs/<id>/particles/`; showcase multi-frame per schedule |

## Staged timing (for paper)

| Stage | Content | On disk |
|---|---|---|
| `shape_stl` | Read STL / build shape | `wall_init` / meta `wall_shape_s` |
| `levelset_build_correct_write` | LevelSet + sign correction + write | **`wall_prewindow`** / `wall_levelset_s` |
| `particle_generation_lattice` | Lattice conformal particles | in `wall_warmup` / `wall_particle_gen_s` |
| `relax_prep_randomize_config` | randomize + first configuration | in `wall_warmup` |
| `relax_loop` | Pure relaxation loop | **`wall_solver`** |
| `diagnostics_probes` / `vtp_or_io` | probe / VTP | `wall_diagnostics` / `wall_vtp` |

## Workflow

```bash
cmake --build /home/yongchuan/SPHinXsys-gpu-paper/build -j --target test_3d_gpu_paper_b1_particle_relaxation
env RUN_SUFFIX=r01 bash /home/yongchuan/SPHinXsys-gpu-paper/docs/gpu_paper_discussion/scripts/run_b1.sh L1 gpu_fp32 smoke
```

## Test order

**Finish CPU first (fp32→fp64, L1→L5), then batch GPU.**  
Done: L1–L3 CPU32/64 benchmark r01 (L3 N≈7.65e6; CPU32/64 relax≈328/416s).  
**L4 CPU32: `EXIT:139` segfault (not compile failure)**  
Stages: `randomize`/`cell_linked_list` OK → **dies in `inner_relation`**. N≈5.5e7–5.9e7.  

**Root cause (highly suspected)**: FP32 build `UnsignedInt = uint32_t` (`base_data_type.h`). Neighbor CSR `particle_offset` / `neighbor_index` and `exclusive_scan` totals use it. Default `h/dp=1.3`, Wendland cutoff `R=2h=2.6·dp`, bulk mean neighbors ~70;  
`N_L4 × ~70 ≈ 3.9e9–4.3e9`, near/exceeds `2³²−1≈4.29e9`. Scan overflow corrupts offsets → neighbor table OOB → segfault.  
L3 (N≈7.6e6, total ~5e8) well below limit; **refinement↑ hits 32-bit total neighbor entry cap**.  
Compare: FP64 build `UnsignedInt = size_t` (64-bit), same level should avoid overflow (memory still huge).  

**Verified**: `B1_L4_cpu_fp64_smoke_r01diag` **EXIT:0**, N=58,855,890, I=100, `relax_loop≈350s` (same level FP32 segfaults in `inner_relation`). Confirmed FP32/`uint32` neighbor CSR overflow.  
Library fix needs 64-bit neighbor offsets (or split/compress neighbors).  

**L4 CPU64 benchmark r01**: EXIT:0, N≈60.5M, relax≈3728s (≈62 min), residual@1000≈5.5e-8.  
**L5 CPU64 benchmark r01**: `EXIT:134` **`std::bad_alloc`** — Lattice OK, N=548,784,482; neighbor/config allocation OOM. Neighbor CSR rough ~70×N×8 B ≈ **~300 GB**, machine ~125 GB only. Unlike L4-FP32 uint32 overflow, this is **true insufficient memory**.  

CPU wrap-up: L1–L3 both ends + L4-64 usable; L4-32 / L5 marked blocked.  

**GPU FP32**: L1–L3 benchmark r01 OK (relax vs CPU32 ≈ **6.0 / 6.9 / 7.1×**); levelset close to CPU.  
**L4 GPU smoke**: `EXIT:134`, dies in `inner_relation`, `CUDA_ERROR_ILLEGAL_ADDRESS` — same class as CPU32 uint32 neighbor CSR overflow (device OOB). L4/L5 GPU blocked.

## Status

| Item | Notes |
|---|---|
| Geometry | Frozen STL; **no shape edit** |
| Timing | levelset / particle gen / relax split recorded |
| Progress | GPU L1–L3 official levels complete; L4+ both ends blocked |