# User run card #5 — B1 smoke gate

Set variables first (required in new shell):

```bash
source /opt/intel/oneapi/setvars.sh --force
export CUDA_VISIBLE_DEVICES=1
ROOT=/home/yongchuan/SPHinXsys-gpu-paper
DISC=$ROOT/docs/gpu_paper_discussion
```

## 1. Build

```bash
ninja -C $ROOT/build_gpu_fp32_r5 test_3d_gpu_paper_b1_particle_relaxation
ninja -C $ROOT/build_cpu_fp32_r5 test_3d_gpu_paper_b1_particle_relaxation
```

## 2. Smoke (tmux recommended)

```bash
tmux new -s gp_b1_gate -d "
source /opt/intel/oneapi/setvars.sh --force
export CUDA_VISIBLE_DEVICES=1
ROOT=/home/yongchuan/SPHinXsys-gpu-paper
DISC=\$ROOT/docs/gpu_paper_discussion
RUN_SUFFIX=m3gate01 bash \$DISC/scripts/run_b1.sh L1 gpu_fp32 smoke 100
RUN_SUFFIX=m3gate01 bash \$DISC/scripts/run_b1.sh L2 gpu_fp32 smoke 100
GPU_PAPER_NUM_THREADS=64 RUN_SUFFIX=m3gate01 bash \$DISC/scripts/run_b1.sh L1 cpu_fp32 smoke 100
"
tmux attach -t gp_b1_gate
```

Expect: `EXIT:0` + `VALIDATE:PASS`; log/manifest has particle count, iterations, phase timing.

## 3. Paste back

```text
B1 L1/L2 gpu smoke: EXIT/VALIDATE / N= / wall=
B1 L1 cpu t64 smoke: EXIT/VALIDATE / N= / wall=
```

## Do not

- Do not start L4/L5 full length first (historical overflow/memory risk)  
- Do not start B1 formal ×3 until smoke passes; then pick COMMON (taskbook candidate L2 I=1000)  