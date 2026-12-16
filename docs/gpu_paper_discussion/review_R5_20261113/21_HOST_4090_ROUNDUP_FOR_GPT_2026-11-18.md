# 4090 + 64-core host R5 work summary (for GPT / paper discussion)

Date: 2026-11-18  
Machine: local RTX 4090 (runs default `CUDA_VISIBLE_DEVICES=1`) + Threadripper-class 64-core CPU baseline (`GPU_PAPER_NUM_THREADS=64`; 128 logical cores recorded only)  
Repo: `SPHinXsys-gpu-paper`; revision: **R5**  
External pack: `docs/gpu_paper_discussion/releases/R5_COMMON_B4B2B1_2026-11-18.zip`

---

## 0. One line

On this host: **performance COMMON (B4/B2/B1)**, **physics correctness matrix (A1–A5)**, **B3 limited diagnosis**, and collection/identity gates are done; **C1 official ×3 not started**. Paper GPU speedup headline numbers should prefer B-group ×3 medians; A-group proves GPU↔CPU physics agreement — do not treat small-scale wall time as saturated speedup.

---

## 1. Engineering and gates (underpins data trust)

- Separate builds: `build_gpu_fp32_r5` (SYCL ON) / `build_cpu_fp32_r5` (SYCL OFF); `GPU_PAPER_EXPECT_BACKEND` identity check  
- Unified runner: `post_validate_run.sh` + `validate_run_outputs.py` (non-finite, identity, EXIT)  
- TBB: `GPU_PAPER_NUM_THREADS`; SYCL group: `GPU_PAPER_GROUP` (default 64 for main comparison)  
- Diagnostic sync: `prepareForOutput` / host sync (fixed E01 wavefront freeze, E02 heat flux all zero)  
- Legacy results rule: NaN still marked ok, frozen wavefront, fake CPU, old 15-point profiles, etc. **never accepted for this revision release**

---

## 2. Paper performance main-table candidates (B-group COMMON) — **cite first**

All FP32, official VTP off, GPU ×3 median; CPU baseline pinned to **64 threads**.

### 2.1 B4 passive cantilever (primary solid-performance candidate; replaces B3)

| Item | Value |
|---|---|
| Config | L4, PH/dp=48, N≈331776, T=1 s, group≈64 |
| GPU wall median | **≈62.54 s** (62.29 / 62.56 / 62.54) |
| CPU t64 wall median | **≈466.06 s** |
| Speedup CPU/GPU | **≈7.45×** |
| Tip end state | ≈−0.0397 (GPU↔CPU same order) |
| External | `ready_for_external_benchmark=true` |

Also: thread sweep 1/8/16/32/64 ×1 each available; old CPU points not pinned to 64 are not main comparison.

### 2.2 B2 3D dam break (stratified)

| Use | Tier | Median wall | Notes |
|---|---|---:|---|
| **GPU performance COMMON** | L3 (LH/dp=40), T=10 | **≈9.60 s** | ×3; xmax≈5.37 |
| **Same-tier speedup** | L2 GPU / CPU t64 | 3.04 / 4.73 s | ≈**1.56×** (small scale, GPU not saturated) |
| L3 CPU FP32 | — | — | **Not official point** (non-finite failure t≈4–5, evidence retained) |

### 2.3 B1 Stanford bunny particle relaxation

| Item | Value |
|---|---|
| Config | L2, L/dp=160, N≈806345, I=1000 |
| GPU wall median | **≈8.93 s** (solver≈5.59 s) |
| CPU t64 wall median | **≈53.91 s** (solver≈50.17 s) |
| Speedup | wall ≈**6.04×**; solver ≈**8.98×** |
| residual@1000 | ~5–6e-6 order |

### 2.4 B3 twisting column — **not in performance main table**

Limited diagnosis: L2 full run OK; L3 FP32 `timestep_collapse`; L3 CPU64 full run OK. Paper solid performance should use **B4**; B3 only for stability discussion.

---

## 3. Paper correctness / physics acceptance (A-group M2) — **proves GPU results trustworthy**

Uniform: GPU FP32 + CPU FP32 t64, L1–L3; official suffix `m2*`; legacy `r01/ck/share` not accepted for this revision.

### 3.1 A1 mixed Poiseuille (T=4, 101-point profile)

| Tier | GPU wall | CPU wall | L2/Uf (GPU) | \|Q−Qa\|/Qa@4 (GPU) |
|---|---:|---:|---:|---:|
| L1 | 5.04 | 4.86 | 0.00247 | 0.059 |
| L2 | 10.63 | 14.55 | 0.00485 | 0.021 |
| L3 | 24.17 | 58.62 | 0.00306 | 0.008 |

prescribed Δp=0.1; measured Δp and profile error listed separately; flow closure improves with mesh refinement.

### 3.2 A2 oscillating beam (T=2, tip + SVK strain energy)

| Tier | GPU/CPU wall | Window amplitude | Period s |
|---|---|---:|---:|
| L1 | 23.4 / 15.6 | 0.1126 | 0.278 |
| L2 | 27.5 / 49.4 | 0.1102 | 0.267 |
| L3 | 57.6 / 190.0 | 0.1092 | 0.265 |

GPU↔CPU tip/amplitude/period match per tier; stride downsampling amplitude change ≤~2%. ENOG table comparison still external.

### 3.3 A3 window-frame heat transfer D4 (**pseudo-time** 0.02, not real seconds)

| Tier | GPU/CPU wall | heat_int / heat_ext | Φ min/max |
|---|---|---|---|
| L1 | 2.8 / 5.6 | 535.9 / −534.9 | 1.73–18.57 |
| L2 | 11.7 / 54.4 | 530.2 / −529.3 | 1.79–18.56 |
| L3 | 84.4 / 821 | 528.4 / −526.3 | 1.82–18.54 |

Heat flux nonzero and GPU↔CPU match; COMSOL L2D/Uf **not fabricated** (`not_collected`). L3 tend≈0.022 is block overshoot.

### 3.4 A4 two-phase dam break (tau=10; geometry **not** literature-matched)

| Tier | GPU/CPU wall | x_front end≈ |
|---|---|---:|
| L1 | 4.4 / 5.2 | 5.28 |
| L2 | 11.5 / 16.9 | 5.29 |
| L3 | 27.9 / 71.2 (CPU=`m2r02`) | 5.30 |

Wavefront/vmax not frozen (E01 fixed); water mass conserved. Literature error must wait for frozen geometry. L3 CPU `m2r01` SIGSEGV retained.

### 3.5 A5 FSI2 (T=200; shared Reload; no ALIGN)

| Tier | GPU/CPU wall | tip_disp_y 175–200 half-amplitude |
|---|---|---:|
| L1 | 42 / 39 | 0.344 / 0.242 |
| L2 | 85 / 120 | 0.802 / 0.784 |
| L3 | 187 / 472 | 0.910 / 0.907 |

Boundary is emitter/disposer (not classical periodic); amplitude rise with mesh quantified; L3 both ends nearly match.

---

## 4. Explicitly do not put in paper main conclusions

- C1 gearbox official ×3 / legacy “fake CPU” long runs  
- B3 fine-tier performance numbers; B2 L3 CPU  
- Legacy CPU wall not pinned to 64 threads  
- A3 pseudo-time as real seconds; A4 “literature error” on non-matched geometry  
- Small-scale points (e.g. B2 L2, some A1 L1) wall as “GPU saturated speedup”  
- Fake errors when COMSOL / ENOG digitized tables incomplete  

---

## 5. Data on disk (authoritative draft paths)

| Content | Path |
|---|---|
| B4/B2/B1 host drafts | `results/{B4,B2,B1}_*/releases/*_R5_HOST_DRAFT.md` |
| A1–A5 physics drafts | `results/A*/releases/*_R5_M2_HOST_DRAFT.md` |
| B3 limited | `results/B3_twisting_column/releases/B3_R5_LIMITED_DIAG_DRAFT.md` |
| A-group wrap-up | `review_R5_20261113/17_A_GROUP_M2_ROUNDUP_2026-11-18.md` |
| B4 vs B3 / M5 index | `review_R5_20261113/20_M5_RELEASE_INDEX_AND_B4_VS_B3.md` |
| External zip | `releases/R5_COMMON_B4B2B1_2026-11-18.zip` |

Raw runs: `results/<case>/runs/<run_id>/` (`run_summary.csv`, `probes.csv`, `exit_status.json`).

---

## 6. Discussion prompts for GPT

1. Performance main figure: which three cases (suggest B4/B2-L3-GPU/B1), speedup from wall or solver?  
2. Should B2 also report L2 same-tier small speedup (unsaturated)?  
3. A-group: what goes in body vs appendix; how to phrase A5 boundary adaptation?  
4. A3 heat flux: is Average-proxy enough, or must wait for COMSOL?  
5. After external 3090Ti/2080S returns, how to list with this host 4090 median (avoid mixed drivers / fabricated chip-only ratios)?  