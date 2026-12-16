# User run card #8 — A1 M2 gate smoke

```bash
source /opt/intel/oneapi/setvars.sh --force
export CUDA_VISIBLE_DEVICES=1
ROOT=/home/yongchuan/SPHinXsys-gpu-paper
DISC=$ROOT/docs/gpu_paper_discussion
```

## 1. Build

```bash
ninja -C $ROOT/build_gpu_fp32_r5 test_2d_gpu_paper_a1_poiseuille
ninja -C $ROOT/build_cpu_fp32_r5 test_2d_gpu_paper_a1_poiseuille
```

## 2. Smoke (tmux)

```bash
tmux new -s gp_a1_gate -d "
source /opt/intel/oneapi/setvars.sh --force
export CUDA_VISIBLE_DEVICES=1
ROOT=/home/yongchuan/SPHinXsys-gpu-paper
DISC=\$ROOT/docs/gpu_paper_discussion
RUN_SUFFIX=m2gate01 bash \$DISC/scripts/run_a1_validate.sh L1 gpu_fp32 smoke
GPU_PAPER_NUM_THREADS=64 RUN_SUFFIX=m2gate01 bash \$DISC/scripts/run_a1_validate.sh L1 cpu_fp32 smoke
"
tmux attach -t gp_a1_gate
```

Expect: `EXIT:0` + `VALIDATE:PASS`; manifest `profile_n_points=101`; probes include `pressure_drop_measured`, `cum_mass_*`; u_center varies in time.

## 3. After smoke passes: L1 full-length lead (then open L2/L3 matrix)

```bash
tmux new -s gp_a1_lead -d "
source /opt/intel/oneapi/setvars.sh --force
export CUDA_VISIBLE_DEVICES=1
ROOT=/home/yongchuan/SPHinXsys-gpu-paper
DISC=\$ROOT/docs/gpu_paper_discussion
RUN_SUFFIX=m2lead01 bash \$DISC/scripts/run_a1_validate.sh L1 gpu_fp32 validate
GPU_PAPER_NUM_THREADS=64 RUN_SUFFIX=m2lead01 bash \$DISC/scripts/run_a1_validate.sh L1 cpu_fp32 validate
"
```

L1 GPU full length on the order of tens of seconds; CPU t64 ~1 minute (old 15-point reference).

## 4. Paste back

```text
A1 L1 gpu/cpu smoke: EXIT/VALIDATE / profile_n= / u_center moving? / cum_mass_net=
A1 L1 gpu/cpu validate lead: L2/Linf / wall=
```