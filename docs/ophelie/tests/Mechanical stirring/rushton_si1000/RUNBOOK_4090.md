# Rushton Si1000 — 运行手册（4090 / 本机）

配合：`STATUS_zh.md`、`../RUSHTON_SI1000_BOUNDARY_REPAIR_CURSOR_PLAN_2026-11-30.md`  
**算例与工具在 tests，不在 docs。**

## 0. 准备

```bash
source /opt/intel/oneapi/setvars.sh --force
export ONEAPI_DEVICE_SELECTOR=cuda:gpu

# 独立构建树（勿写入源码树）
export OPHELIE_BUILD="$PWD/build-rushton"
# cmake -S . -B "$OPHELIE_BUILD" ...（沿用本机 Ophelie SYCL 选项）

cmake --build "$OPHELIE_BUILD" --target \
  test_3d_ophelie_rushton_si1000_glass_relax \
  test_3d_ophelie_rushton_si1000_rigid -j"$(nproc)"

RELAX=$OPHELIE_BUILD/tests/extra_source_and_tests/3d_examples/test_3d_ophelie_rushton_si1000_glass_relax/bin
RUN=$OPHELIE_BUILD/tests/extra_source_and_tests/3d_examples/test_3d_ophelie_rushton_si1000_rigid/bin
RELOAD=$RELAX/reload_boundary_v1
KIT=$PWD/tests/extra_source_and_tests/3d_examples/ophelie_rushton_si1000
```

联调可用 `--geometry=client_cad`（液体 0.60 mm / 转子 0.25 mm）；Hall 主验收用 `hall_nominal`。  
运行产物只在 `$OPHELIE_BUILD/.../bin/`，**不要拷进 git / docs**。

## G0 — 几何与播粒

```bash
cd "$RELAX"
./test_3d_ophelie_rushton_si1000_glass_relax \
  --geometry=hall_nominal --bodies=all \
  --dp=0.0005 --freeboard=0.005 --relax-steps=300 \
  --reload-dir="$RELOAD"
```

放行：`n_wall/n_lid/n_rotor/n_glass>0`；`z_fs` 低于 `z_lid`（默认 freeboard 5 mm）。

## G1 — 0 rpm 重力 0.2 s

```bash
cd "$RUN"
./test_3d_ophelie_rushton_si1000_rigid \
  --geometry=hall_nominal --reload-dir="$RELOAD" \
  --dp=0.0005 --freeboard=0.005 --rpm=0 \
  --hydrostatic-ic --hydro-settle=0.05 \
  --end-time=0.2 --breach-every=25 --no-state-recording
```

放行：无持续 below/above/outR；看绝对 `u_max`（rpm=0 时勿用 `/Vtip`）。

## G2 — 2400 rpm，0.2 s（短采样，可能不满相位箱）

```bash
cd "$RUN"
./test_3d_ophelie_rushton_si1000_rigid \
  --geometry=hall_nominal --reload-dir="$RELOAD" \
  --dp=0.0005 --freeboard=0.005 \
  --hydrostatic-ic --hydro-settle=0.05 \
  --end-time=0.2 --omega-ramp=0.05 --omega-sign=-1 \
  --sample-start-revs=4 --sample-stop-revs=8 --sample-every=5 \
  --breach-every=25 --no-state-recording
```

## G3 — 0.5 s（建议采样窗约 8–18 转）

```bash
cd "$RUN"
./test_3d_ophelie_rushton_si1000_rigid \
  --geometry=hall_nominal --reload-dir="$RELOAD" \
  --dp=0.0005 --freeboard=0.005 \
  --hydrostatic-ic --hydro-settle=0.05 \
  --end-time=0.5 --omega-ramp=0.05 --omega-sign=-1 \
  --sample-start-revs=8 --sample-stop-revs=18 --sample-every=2 \
  --breach-every=50 --no-state-recording
```

## G4 — 1.0 s + Hall 对比

```bash
cd "$RUN"
./test_3d_ophelie_rushton_si1000_rigid \
  --geometry=hall_nominal --reload-dir="$RELOAD" \
  --dp=0.0005 --freeboard=0.005 \
  --hydrostatic-ic --hydro-settle=0.05 \
  --end-time=1.0 --omega-ramp=0.05 --omega-sign=-1 \
  --sample-start-revs=10 --sample-stop-revs=35 --sample-every=2 \
  --breach-every=50 --no-state-recording

"$KIT/tools/run_hall_compare.sh" \
  "$RUN/output/sph_hall_height.csv" \
  "$RUN/output/compare_hall_g4"
```

`phase_csv_*_ok=false` 时勿验收。对比输出写在 `$RUN/output/`，不进 docs。

## 大文件（本机）

见 `$KIT/reference/LOCAL_ONLY_LARGE_FILES.txt`。
