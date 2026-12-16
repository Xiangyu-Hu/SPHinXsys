# User run card (save tokens: compile/run on this machine)

Machine: 4090 host. AI has updated scripts/gates; execute in order and paste back **EXIT / VALIDATE / manifest.backend**.

## 0. Environment (each new shell)

```bash
source /opt/intel/oneapi/setvars.sh --force
export CUDA_VISIBLE_DEVICES=1
DISC=/home/yongchuan/SPHinXsys-gpu-paper/docs/gpu_paper_discussion
ROOT=/home/yongchuan/SPHinXsys-gpu-paper
```

---

## 1. Build (as needed)

```bash
# GPU tree: B4 (and A3/A4/B2 if missing)
ninja -C $ROOT/build_gpu_fp32_r5 \
  test_3d_gpu_paper_b4_passive_cantilever \
  test_2d_gpu_paper_a3_windows_frame_D4 \
  test_2d_gpu_paper_a4_two_phase_dambreak \
  test_3d_gpu_paper_b2_dambreak

# CPU tree: B4 (optional comparison)
ninja -C $ROOT/build_cpu_fp32_r5 test_3d_gpu_paper_b4_passive_cantilever
```

Success: corresponding `bin/test_*` exists with recent mtime.

---

## 2. Gate self-check (seconds, do first)

```bash
# Historical bad samples must fail
python3 $DISC/scripts/validate_run_outputs.py \
  $DISC/results/B2_dambreak/runs/B2_L3_cpu_fp32_benchmark_r01 ; echo B2nan_rc=$?
# expect rc=1

python3 $DISC/scripts/validate_run_outputs.py \
  $DISC/results/C1_gearbox/runs/C1_case8_cpu_fp32_dp0p0012_benchmark_r01 ; echo C1id_rc=$?
# expect rc=1

# Old EinSIMO SYCL tree running cpu must be blocked
bash $DISC/scripts/assert_build_identity.sh \
  /home/yongchuan/SPHinXsys-EinSIMO-gearbox-paper/build cpu fp32 ; echo old_rc=$?
# expect rc=71
```

---

## 3. B4 release short tests (COMMON path first)

```bash
# 3a GPU L1 smoke (~minutes)
RUN_SUFFIX=m1gate01 bash $DISC/scripts/run_b4.sh L1 gpu_fp32 smoke 0.1

# 3b GPU L4 smoke (COMMON candidate scale; use L3 if memory/time tight)
RUN_SUFFIX=m1gate01 bash $DISC/scripts/run_b4.sh L4 gpu_fp32 smoke 0.1

# 3c VTP on/off pairing (same tier/endpoint; compare physics only, not formal timing)
RUN_SUFFIX=m1vtp0 GPU_PAPER_ENABLE_VTP=0 bash $DISC/scripts/run_b4.sh L1 gpu_fp32 smoke 0.1
# showcase enables VTP (script internal gpu+showcase)
RUN_SUFFIX=m1vtp1 bash $DISC/scripts/run_b4.sh L1 gpu_fp32 showcase 0.1
```

Each log end should have: `EXIT:0` and `VALIDATE:PASS`.

Paste back: `run_id`, `EXIT`, `VALIDATE`, `run_manifest.json` `backend`/`sizeof_Real`, and whether tip/kinetic energy vary in time (glance at `probes.csv`).

---

## 4. Optional: A4/B2 regression smoke (confirm E01 still holds)

```bash
RUN_SUFFIX=m1reg01 GPU_PAPER_END_TIME=0.2 bash $DISC/scripts/run_a4_validate.sh L1 gpu_fp32
RUN_SUFFIX=m1reg01 bash $DISC/scripts/run_b2.sh L1 gpu_fp32 smoke 0.2
```

---

## 5. Do not (unless told otherwise)

- C1 CPU / GPU formal ×3 or T=1.05
- Full-tree `ninja` with no target
- Delete or modify historical `results/*/runs` directories

---

## 6. Paste-back template

```text
B4_L1_gpu smoke: EXIT=  VALIDATE=  backend=
B4_L4_gpu smoke: EXIT=  VALIDATE=  tip/energy moving? y/n
VTP pair: tip delta(off vs on) =
validate B2nan_rc=  C1id_rc=  old_cpu_gate_rc=
```