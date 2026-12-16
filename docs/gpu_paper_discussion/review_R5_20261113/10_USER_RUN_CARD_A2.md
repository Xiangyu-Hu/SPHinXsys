# User run card #10 — A2 M2 smoke

```bash
source /opt/intel/oneapi/setvars.sh --force
export CUDA_VISIBLE_DEVICES=1
ROOT=/home/yongchuan/SPHinXsys-gpu-paper
DISC=$ROOT/docs/gpu_paper_discussion
```

## 1. Build

```bash
ninja -C $ROOT/build_gpu_fp32_r5 test_2d_gpu_paper_a2_oscillating_beam
ninja -C $ROOT/build_cpu_fp32_r5 test_2d_gpu_paper_a2_oscillating_beam
```

## 2. Smoke (attach recommended)

```bash
tmux new -s gp_a2_gate
# after attach:
source /opt/intel/oneapi/setvars.sh --force
export CUDA_VISIBLE_DEVICES=1
ROOT=/home/yongchuan/SPHinXsys-gpu-paper
DISC=$ROOT/docs/gpu_paper_discussion
RUN_SUFFIX=m2gate01 bash $DISC/scripts/run_a2_validate.sh L1 gpu_fp32 smoke
GPU_PAPER_NUM_THREADS=64 RUN_SUFFIX=m2gate01 bash $DISC/scripts/run_a2_validate.sh L1 cpu_fp32 smoke
```

Expect: `EXIT:0` / `VALIDATE:PASS`; probes include `strain_energy`; `tip_y` varies in time.

## 3. After pass: L1 lead T=2

```bash
tmux new -s gp_a2_lead -d "
source /opt/intel/oneapi/setvars.sh --force
export CUDA_VISIBLE_DEVICES=1
ROOT=/home/yongchuan/SPHinXsys-gpu-paper
DISC=\$ROOT/docs/gpu_paper_discussion
RUN_SUFFIX=m2lead01 bash \$DISC/scripts/run_a2_validate.sh L1 gpu_fp32 validate
GPU_PAPER_NUM_THREADS=64 RUN_SUFFIX=m2lead01 bash \$DISC/scripts/run_a2_validate.sh L1 cpu_fp32 validate
python3 \$DISC/scripts/postprocess_a2_tip_metrics.py \
  \$DISC/results/A2_oscillating_beam/runs/A2_L1_gpu_fp32_validate_m2lead01
python3 \$DISC/scripts/postprocess_a2_tip_metrics.py \
  \$DISC/results/A2_oscillating_beam/runs/A2_L1_cpu_fp32_validate_t64_m2lead01
"
```

L1 full length on the order of ten-plus seconds.