# Commands for you to run (in order)

Physical duration per Duration V2. A1 L1 GPU FP32 T=4 has passed.

---

## A) Rebuild existing GPU build (resolution env + tightened VTP)

```bash
cd /home/yongchuan/SPHinXsys-gpu-paper/build
ninja test_2d_gpu_paper_a1_poiseuille 2>&1 | tee /home/yongchuan/SPHinXsys-gpu-paper/docs/gpu_paper_discussion/logs/build_a1_gpu_res_env.txt
```

---

## B) New CPU FP32 build (must pass vcpkg toolchain)

Previous failure: `CMAKE_TOOLCHAIN_FILE` not set; Simbody not found.

```bash
ROOT=/home/yongchuan/SPHinXsys-gpu-paper
VCPKG=$ROOT/../vcpkg/scripts/buildsystems/vcpkg.cmake
mkdir -p $ROOT/docs/gpu_paper_discussion/logs
rm -rf $ROOT/build_cpu_fp32
mkdir -p $ROOT/build_cpu_fp32
tmux new-session -d -s gp_build_cpu32 "
  set -o pipefail
  source /opt/intel/oneapi/setvars.sh --force
  cd $ROOT/build_cpu_fp32
  cmake .. -DCMAKE_BUILD_TYPE=Release -DCMAKE_CXX_COMPILER=icpx \
    -DCMAKE_TOOLCHAIN_FILE=$VCPKG \
    -DSPHINXSYS_USE_SYCL=OFF -DSPHINXSYS_USE_FLOAT=ON \
    -DSPHINXSYS_BUILD_EXTRA_SOURCE_AND_TESTS=ON \
    -DSPHINXSYS_BUILD_2D_EXAMPLES=ON -DSPHINXSYS_BUILD_3D_EXAMPLES=ON \
    2>&1 | tee $ROOT/docs/gpu_paper_discussion/logs/build_a1_cpu_fp32.txt
  ninja test_2d_gpu_paper_a1_poiseuille 2>&1 | tee -a $ROOT/docs/gpu_paper_discussion/logs/build_a1_cpu_fp32.txt
  echo EXIT:\${PIPESTATUS[0]} | tee -a $ROOT/docs/gpu_paper_discussion/logs/build_a1_cpu_fp32.txt
"
```

Check: `tail -n 40 $ROOT/docs/gpu_paper_discussion/logs/build_a1_cpu_fp32.txt`

---

## C) New CPU FP64 build

```bash
ROOT=/home/yongchuan/SPHinXsys-gpu-paper
VCPKG=$ROOT/../vcpkg/scripts/buildsystems/vcpkg.cmake
rm -rf $ROOT/build_cpu_fp64
mkdir -p $ROOT/build_cpu_fp64
tmux new-session -d -s gp_build_cpu64 "
  set -o pipefail
  source /opt/intel/oneapi/setvars.sh --force
  cd $ROOT/build_cpu_fp64
  cmake .. -DCMAKE_BUILD_TYPE=Release -DCMAKE_CXX_COMPILER=icpx \
    -DCMAKE_TOOLCHAIN_FILE=$VCPKG \
    -DSPHINXSYS_USE_SYCL=OFF -DSPHINXSYS_USE_FLOAT=OFF \
    -DSPHINXSYS_BUILD_EXTRA_SOURCE_AND_TESTS=ON \
    -DSPHINXSYS_BUILD_2D_EXAMPLES=ON -DSPHINXSYS_BUILD_3D_EXAMPLES=ON \
    2>&1 | tee $ROOT/docs/gpu_paper_discussion/logs/build_a1_cpu_fp64.txt
  ninja test_2d_gpu_paper_a1_poiseuille 2>&1 | tee -a $ROOT/docs/gpu_paper_discussion/logs/build_a1_cpu_fp64.txt
  echo EXIT:\${PIPESTATUS[0]} | tee -a $ROOT/docs/gpu_paper_discussion/logs/build_a1_cpu_fp64.txt
"
```

---

## D) A1 L1 CPU FP32 formal validate (after B build)

```bash
ROOT=/home/yongchuan/SPHinXsys-gpu-paper
BIN=$ROOT/build_cpu_fp32/tests/extra_source_and_tests/2d_examples/test_2d_gpu_paper_a1_poiseuille/bin/test_2d_gpu_paper_a1_poiseuille
RUN=$ROOT/docs/gpu_paper_discussion/results/A1_poiseuille/runs/A1_L1_cpu_fp32_validate_r01
mkdir -p "$RUN" "$ROOT/docs/gpu_paper_discussion/logs"
SESSION=gp_A1_L1_cpu32

tmux new-session -d -s "$SESSION" "
  set -o pipefail
  export GPU_PAPER_RUN_ID=A1_L1_cpu_fp32_validate_r01
  export GPU_PAPER_MODE=validate
  export GPU_PAPER_RUN_DIR=$RUN
  export GPU_PAPER_END_TIME=4.0
  export GPU_PAPER_DH_OVER_DP=20
  export GPU_PAPER_OUTPUT_INTERVAL=4.0
  export GPU_PAPER_ENABLE_VTP=0
  export GPU_PAPER_SCHEDULE_JSON=$ROOT/docs/gpu_paper_discussion/results/A1_poiseuille/schedules/A1_validate_T4_bound.json
  cd \$(dirname $BIN)
  $BIN 2>&1 | tee $ROOT/docs/gpu_paper_discussion/logs/${SESSION}.log
  echo EXIT:\${PIPESTATUS[0]} | tee -a $ROOT/docs/gpu_paper_discussion/logs/${SESSION}.log
"
```

---

## E) A1 L1 CPU FP64 formal validate (after C build)

Same as D; swap paths / `RUN_ID` / `SESSION` to `build_cpu_fp64` and `A1_L1_cpu_fp64_validate_r01` / `gp_A1_L1_cpu64`.

---

## Notes (A1)

- `GPU_PAPER_DH_OVER_DP`: L1=20, L2=40, L3=80  
- A-group CPU trajectories: VTP off by default (L2 GPU only for representative fields)  
- Progress: `bash docs/gpu_paper_discussion/scripts/check_runs.sh`  
- **Watch timesteps**: script uses `tee`; run in foreground, or `tmux attach -t <session>`  

---

## F) Build A2 (existing GPU build, incremental)

```bash
cd /home/yongchuan/SPHinXsys-gpu-paper/build
source /opt/intel/oneapi/setvars.sh --force
cmake ..   # if ninja has no A2 target yet
ninja test_2d_gpu_paper_a2_oscillating_beam 2>&1 | tee /home/yongchuan/SPHinXsys-gpu-paper/docs/gpu_paper_discussion/logs/build_a2_gpu.txt
```

CPU (existing `build_cpu_fp32` / `build_cpu_fp64`):

```bash
cd /home/yongchuan/SPHinXsys-gpu-paper/build_cpu_fp32 && ninja test_2d_gpu_paper_a2_oscillating_beam
cd /home/yongchuan/SPHinXsys-gpu-paper/build_cpu_fp64 && ninja test_2d_gpu_paper_a2_oscillating_beam
```

(If target missing: run `cmake ..` in that directory first, then ninja.)

---

## G) A2 short test (optional, T=0.05)

```bash
ROOT=/home/yongchuan/SPHinXsys-gpu-paper
BIN=$ROOT/build/tests/extra_source_and_tests/2d_examples/test_2d_gpu_paper_a2_oscillating_beam/bin/test_2d_gpu_paper_a2_oscillating_beam
source /opt/intel/oneapi/setvars.sh --force
export CUDA_VISIBLE_DEVICES=1
export GPU_PAPER_RUN_ID=A2_smoke_r01 GPU_PAPER_MODE=validate
export GPU_PAPER_RUN_DIR=$ROOT/docs/gpu_paper_discussion/results/A2_oscillating_beam/runs/A2_smoke_r01
export GPU_PAPER_END_TIME=0.05 GPU_PAPER_DH_OVER_DP=10 GPU_PAPER_ENABLE_VTP=0
export GPU_PAPER_SCHEDULE_JSON=$ROOT/docs/gpu_paper_discussion/results/A2_oscillating_beam/schedules/A2_validate_T2_bound.json
mkdir -p "$GPU_PAPER_RUN_DIR"
cd $(dirname $BIN) && $BIN
```

---

## H) A2 L1 GPU formal (T=2, timesteps visible in terminal)

```bash
bash /home/yongchuan/SPHinXsys-gpu-paper/docs/gpu_paper_discussion/scripts/run_a2_validate.sh L1 gpu_fp32
```

Or tmux:

```bash
tmux new-session -s gp_A2_L1_gpu "bash /home/yongchuan/SPHinXsys-gpu-paper/docs/gpu_paper_discussion/scripts/run_a2_validate.sh L1 gpu_fp32"
```

General: `run_a2_validate.sh <L1|L2|L3> <gpu_fp32|cpu_fp32|cpu_fp64>`  
(A2 DH means **PH/dp**: L1=10, L2=20, L3=40; VTP on L2 GPU only.)

---

## I) Build A4 (GPU / CPU FP32 / CPU FP64, incremental)

GPU (existing `build/`; if target missing, `cmake ..` first):

```bash
cd /home/yongchuan/SPHinXsys-gpu-paper/build
cmake .. >/dev/null
ninja test_2d_gpu_paper_a4_two_phase_dambreak 2>&1 | tee /home/yongchuan/SPHinXsys-gpu-paper/docs/gpu_paper_discussion/logs/build_a4_gpu.txt
echo EXIT:${PIPESTATUS[0]} | tee -a /home/yongchuan/SPHinXsys-gpu-paper/docs/gpu_paper_discussion/logs/build_a4_gpu.txt
```

CPU FP32 / FP64:

```bash
ROOT=/home/yongchuan/SPHinXsys-gpu-paper
cd $ROOT/build_cpu_fp32 && cmake .. >/dev/null && ninja test_2d_gpu_paper_a4_two_phase_dambreak 2>&1 | tee $ROOT/docs/gpu_paper_discussion/logs/build_a4_cpu_fp32.txt
echo EXIT:${PIPESTATUS[0]} | tee -a $ROOT/docs/gpu_paper_discussion/logs/build_a4_cpu_fp32.txt
cd $ROOT/build_cpu_fp64 && cmake .. >/dev/null && ninja test_2d_gpu_paper_a4_two_phase_dambreak 2>&1 | tee $ROOT/docs/gpu_paper_discussion/logs/build_a4_cpu_fp64.txt
echo EXIT:${PIPESTATUS[0]} | tee -a $ROOT/docs/gpu_paper_discussion/logs/build_a4_cpu_fp64.txt
```

## J) A4 L1 validate (T=10, N=/Time= visible in terminal)

```bash
bash /home/yongchuan/SPHinXsys-gpu-paper/docs/gpu_paper_discussion/scripts/run_a4_validate.sh L1 gpu_fp32
```

tmux:

```bash
tmux new-session -s gp_A4_L1_gpu "bash /home/yongchuan/SPHinXsys-gpu-paper/docs/gpu_paper_discussion/scripts/run_a4_validate.sh L1 gpu_fp32"
```

General: `run_a4_validate.sh <L1|L2|L3> <gpu_fp32|cpu_fp32|cpu_fp64>`  
(`GPU_PAPER_DH_OVER_DP` = **LH/dp**: L1=20, L2=40, L3=80; VTP on L2 GPU only. Geometry is CK source, not paper-matched.)

---

## K) Build B2 (one line per backend; cmake first if target missing)

```bash
cd /home/yongchuan/SPHinXsys-gpu-paper/build && cmake .. >/dev/null && ninja test_3d_gpu_paper_b2_dambreak 2>&1 | tee /home/yongchuan/SPHinXsys-gpu-paper/docs/gpu_paper_discussion/logs/build_b2_gpu.txt; echo EXIT:${PIPESTATUS[0]} | tee -a /home/yongchuan/SPHinXsys-gpu-paper/docs/gpu_paper_discussion/logs/build_b2_gpu.txt
```

```bash
cd /home/yongchuan/SPHinXsys-gpu-paper/build_cpu_fp32 && cmake .. >/dev/null && ninja test_3d_gpu_paper_b2_dambreak 2>&1 | tee /home/yongchuan/SPHinXsys-gpu-paper/docs/gpu_paper_discussion/logs/build_b2_cpu_fp32.txt; echo EXIT:${PIPESTATUS[0]} | tee -a /home/yongchuan/SPHinXsys-gpu-paper/docs/gpu_paper_discussion/logs/build_b2_cpu_fp32.txt
```

```bash
cd /home/yongchuan/SPHinXsys-gpu-paper/build_cpu_fp64 && cmake .. >/dev/null && ninja test_3d_gpu_paper_b2_dambreak 2>&1 | tee /home/yongchuan/SPHinXsys-gpu-paper/docs/gpu_paper_discussion/logs/build_b2_cpu_fp64.txt; echo EXIT:${PIPESTATUS[0]} | tee -a /home/yongchuan/SPHinXsys-gpu-paper/docs/gpu_paper_discussion/logs/build_b2_cpu_fp64.txt
```

## L) B2 short test / formal (scripts)

```bash
bash /home/yongchuan/SPHinXsys-gpu-paper/docs/gpu_paper_discussion/scripts/run_b2.sh L2 gpu_fp32 smoke 0.2
```

```bash
bash /home/yongchuan/SPHinXsys-gpu-paper/docs/gpu_paper_discussion/scripts/run_b2.sh L3 gpu_fp32 benchmark
```
