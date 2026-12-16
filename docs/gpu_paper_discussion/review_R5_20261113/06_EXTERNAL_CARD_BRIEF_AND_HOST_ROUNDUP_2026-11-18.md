# R5 external-card task brief + 4090 host round summary

Date: 2026-11-18  
Purpose: ① Send to 3090Ti / 2080S external GPUs or GPT review; ② This-machine end-of-round inventory.  
Basis: `GPU_PAPER_R5_PARALLEL_TASKBOOKS_2026-11-13.zip` + three frozen HOST_DRAFTs on host.

---

## A. Should this machine (4090 + 64 cores) keep running?

### This-round performance COMMON track: **can pause**

| case | Host status | Notes |
|---|---|---|
| B4 | **Frozen** L4 GPU×3 + CPU t64×3; thread sweep 1/8/16/32/64×1 | External batch 1 |
| B2 | **Frozen** L3 GPU×3; L2 CPU/GPU same-tier×3; L3 CPU **not an official point** | External batch 2 |
| B1 | **Frozen** L2 GPU×3 + CPU t64×3 | External batch 3 |

Gates (identity, NaN, EXPECT_BACKEND, validate) wired into runners.

### Work **still on** this machine but not “must finish immediately” this round

| Priority | Work | Notes |
|---|---|---|
| High (handoff) | **Formal external release bundle** (not HOST_DRAFT only) | Taskbook requires `ready=true` + `commands.md` + checksums + `validate` policy; three HOST_DRAFTs let externals pre-build/pre-check; **formal triple-repeat waits for formal bundle or explicit “draft is release”** |
| Medium | A1–A5 physics acceptance (M2) | Paper correctness track; **does not block** external B-group; large effort |
| Medium/low | C1 longer lead → then discuss formal×3 | Host smoke passed; **forbidden** direct×3 / old fake “CPU” baseline |
| Low | B4 thread sweep extra×3; B3 quota diagnostic; M1 leftovers (heat-flux units, reduction check, instrumentation overhead) | Non-blockers |

**Conclusion**: Performance matrix main runs on host are complete; if the question is only “run another night of benchmarks”, **no need**. Highest value next: **ship formal external bundle** and/or start **A-group physics**; both are doc/acceptance heavy, not forced GPU saturation.

---

## B. Task summary for 3090Ti / other GPUs (forwardable)

### B.0 Who you are, what you do

- **Role**: Reproduce host-accepted COMMON **performance** cases; measure wall time, not a dev machine.
- **Do not**: A1–A5 three-tier validation; five-tier resolution sweeps; local-size tuning; paper-showcase VTP; change physics/BC then claim formal runs.
- **Principles**: Same physics config, same window, same precision, minimal diagnostics, no VTP on formal runs; **separate process ×3**; refuse overwrite if directory exists.

### B.1 Can do now vs must wait

| Phase | Now? | Content |
|---|---|---|
| X0 environment identity inventory | **Immediately** | GPU UUID/model, driver, oneAPI, disk; read-only report |
| X1 source/build isolation | **Immediately (with tree)** | Separate `source/<release>/`, `build/<release>/<device>/`; do not guess paths |
| X2 low-cost smoke | **Parallel with host OK** | B4/B2 coarse tier once; B1 asset check first; tag `smoke_only` |
| X3 formal COMMON×3 | **Per-case when ready** | See table; verify hash → lead → ×3 → return |
| X4 C1 | **Wait for C1-specific release** | Separate budget; do not copy old cpu/gpu long-run scripts |

> Host state (2026-11-18): formal external bundle published  
> `docs/gpu_paper_discussion/releases/R5_COMMON_B4B2B1_2026-11-18.zip`  
> (same-named directory; `cases/*/release.json` has `ready_for_external_benchmark=true`; entry `commands.md`).  
> After pickup run B4→B2→B1; old HOST_DRAFT still useful for numeric comparison—this zip is authoritative.

### B.2 Formal matrix (host candidates → verified on 4090)

| Priority | case | COMMON | Window | Formal run | 4090 host reference wall (median) |
|---|---|---|---|---|---|
| 1 | **B4** passive cantilever | L4, PH/dp≈48, N≈331776 | T=0–1 s | GPU FP32, group=64, ×3 | ≈**62.5 s** |
| 2 | **B2** 3D dam break | L3, LH/dp=40 | T=0–10 | same ×3 | ≈**9.60 s** |
| 3 | **B1** bunny relaxation | L2, L_char/dp=160, N≈806345 | I=1000 | same ×3 | wall≈**8.93 s** (solver≈5.6 s) |
| Industrial | **C1** gearbox | case8, dp=0.0012 candidate, T=1.05 | **Not released** | — | Host smoke only; do not start formal |
| Later | C2/C3 | Not frozen | Do not start | — | — |

All three released → **9** formal GPU runs per card (excluding smoke/lead). C1 adds +3, needs separate release.

**VRAM negotiation**: Record peak on lead; if 2080S OOM → downgrade all devices in new release (4090 also re-run common point), or keep COMMON and mark missing—**forbidden to change dp locally and report success**.

### B.3 Hard rules (review focus)

1. **Do not use old bundles as formal**: Old g1007 / 48-run / old C1 “CPU” results, B2 with NaN still marked ok, A4/B2 with frozen wavefront—none may enter new rollup.  
2. **Identity**: `GPU_PAPER_EXPECT_BACKEND=gpu`; log must show real GPU name; Real=fp32; group printed (target G64).  
3. **Diagnostics**: Without VTP, tip/wavefront/residual etc. must change in time/iteration; after run use host `validate_run_outputs.py` (or package equivalent).  
4. **Failure**: Timeout/OOM → `blocked_budget`, **forbidden to shorten endpoint and claim success**; one case failure does not block other released cases.  
5. **Bugs**: Externals do not “fix and run formal”; return minimal evidence, wait for host unified release.  
6. **B4 physics**: No classical damping; do not treat dynamic deflection as static damping result.  
7. **B2**: Do not claim analytic pressure peak precision from 51-point diagnostics.  
8. **B1**: Fixed I + auditable mass/residual; disable auto large VTP.

### B.4 Suggested external execution order

1. X0 report → return device info.  
2. Receive **B4** release → verify → lead → ×3 → return.  
3. **B2** same flow.  
4. **B1** same flow.  
5. **C1** only after dedicated release + budget acceptance.

### B.5 Minimum return bundle

```text
device_report / build_identity / run_*/(stdout, manifest, probes, validate)
release_receipts / README_zh（completed n, failures, blocks, release compliance)
```

Do not send full build, private keys, large VTP dumps. Speedup vs 4090/CPU computed by **host merge**.

### B.6 Checklist when attaching for GPT review

- [ ] Confused HOST_DRAFT with formal ready release?  
- [ ] Asked externals to do A-group or change physics?  
- [ ] ×3 separate processes, no directory overwrite?  
- [ ] OOM/timeout forbids truncation?  
- [ ] C1 mistakenly started?  
- [ ] Old NaN/fake CPU/frozen wavefront excluded?

---

## C. This-round host work overview (code / docs / results)

### C.1 Goals and completion boundary

This round (R5, M0–M1 + B-group COMMON): Fix capture and identity gates; freeze **B4/B2/B1** performance COMMON drafts on 4090; **did not** complete A-group formal physics matrix or C1 formal×3.

### C.2 Code and scripts (key paths)

| Category | Path | Role |
|---|---|---|
| Host D2H | `tests/.../extra_src/shared/gpu_paper/gpu_paper_host_sync.h` | `prepareForOutput`; `assertGpuPaperBackendIdentity` |
| Threads/group | `.../gpu_paper_sycl_group.h` | `GPU_PAPER_GROUP`; `GPU_PAPER_NUM_THREADS`→TBB |
| A3 heat flux | `diffusion_dynamics_ck.hpp` + A3 case; field `TransferFrom{ContactBody}` | Fix E02 all-zero |
| A4/B2 | sync before diagnostics in case | Fix E01 wavefront/vmax freeze |
| B1/B2/B4 | each `*.cpp` | identity + TBB pin |
| Build | `docs/.../scripts/configure_r5_builds.sh`; `build_cpu_fp32_r5` / `build_gpu_fp32_r5` | CPU=SYCL OFF; GPU=SYCL ON |
| Identity | `assert_build_identity.sh` | C1 etc.: declared cpu cannot sit on SYCL=ON tree |
| Acceptance | `validate_run_outputs.py` + `post_validate_run.sh` | NaN/identity/static diag; wired to `run_*.sh` |
| Runner | `run_b1.sh` / `run_b2.sh` / `run_b4.sh` | r5 paths, EXPECT_BACKEND, thread suffix, VALIDATE |

Build convention: `CUDA_VISIBLE_DEVICES=1` (this machine prefers GPU1); paper CPU baseline **64** threads.

### C.3 Documentation

| Doc | Content |
|---|---|
| `review_R5_20261113/00_M0_INVENTORY.md` | Historical inventory |
| `01_M1_PROGRESS.md` | Gates and B4/B2/B1 progress |
| `04_HOST_COMMON_STATUS.md` | Three-case COMMON summary |
| `05_USER_RUN_CARD_B1.md` | B1 run card |
| `DEVICE_IDENTITY_AND_CPU_BASELINE.md` | C1 fake CPU evidence |
| `results/B4_.../releases/B4_L4_R5_HOST_DRAFT.md` | B4 release draft |
| `results/B2_.../releases/B2_R5_HOST_DRAFT.md` | B2 release draft |
| `results/B1_.../releases/B1_L2_R5_HOST_DRAFT.md` | B1 release draft |
| Each case `NOTES.md` | Run log updates |

### C.4 Key numeric results (4090 host, FP32, validate PASS)

**B4 L4** (N≈331776, T=1)  
- GPU×3 median wall ≈ **62.5 s**  
- CPU t64×3 median ≈ **466 s** → ≈ **7.45×**  
- Thread sweep 1/8/16/32/64×1 done  

**B2**  
- GPU L3×3 median wall ≈ **9.60 s** (COMMON)  
- L2 CPU/GPU×3: CPU≈4.73 s / GPU≈3.04 s ≈ **1.56×** (small scale, GPU unsaturated)  
- L3 CPU FP32: this revision validate **non-finite failure** → **not an official point**; no cross-tier speedup  

**B1 L2** (N≈806345, I=1000)  
- GPU×3 median wall ≈ **8.93 s** (solver≈5.59 s)  
- CPU t64×3 median wall ≈ **53.91 s** (solver≈50.17 s)  
- ≈ **6.04×** wall / ≈ **8.98×** solver  

**Gate short tests (sample)**  
- A4/B2: wavefront/vmax vary in time (E01)  
- A3: internal/external heat flux non-zero (E02)  
- C1: fake CPU historical point caught by validate; real host smoke `m1host01` short T only  

### C.5 Still forbidden (carry forward)

- Using `C1_..._benchmark_r01` (actually CUDA) as CPU baseline  
- C1 formal ×3 (without explicit user launch and budget acceptance)  
- B2 L3 CPU failure point or L2 CPU vs L3 GPU mixed speedup  
- Destroying old runs; default full rebuild  

### C.6 Suggested “next session” entry points

1. Upgrade three HOST_DRAFTs to external bundle with `commands.md` + checksums; or  
2. Open A1 (or A2) physics acceptance template; or  
3. User names C1 long lead before starting.

---

## D. One-line handoff

> 4090 host R5: capture/identity gates in place; B4/B2/B1 COMMON host ×3 complete and HOST_DRAFT writable. Externals run GPU×3 per B4→B2→B1 after formal release (or explicit draft release); C1 and A-group remain host follow-up—do not rush on external cards.