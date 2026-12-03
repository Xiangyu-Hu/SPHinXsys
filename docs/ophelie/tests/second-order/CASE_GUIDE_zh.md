# 二阶精度验证算例说明（最终两例）

本文说明两套 **KEEP** 算例：如何运行、软件化后应输出什么、与哪些量对比。  
开发背景见 [`DEVELOPMENT_LOG.md`](./DEVELOPMENT_LOG.md)。

| Case ID | 交付包 | 物理 | 验收拟合斜率（本机实测） |
|---|---|---|---:|
| `verify_interior_viscous_order` | [`verify_interior_viscous_order/`](./verify_interior_viscous_order/) | 内域粘性（无壁） | ≈ 1.98 |
| `verify_interior_heat_order` | [`verify_interior_heat_order/`](./verify_interior_heat_order/) | 内域导热（无壁） | ≈ 1.93 |

共同口径：

- **无固壁**、双周期、完整核支撑  
- **t=0 一次算子**（不做时间推进）  
- 三档粒距：`Δp` 对应 `*/20`、`*/40`、`*/80`  
- 主误差：体积加权相对 L₂  
- 定阶：相邻观测阶 + 三档 `log E`–`log Δp` 拟合斜率；建议验收带 **1.8–2.2**

---

## 1. 内域粘性 · `verify_interior_viscous_order`

### 1.1 物理与冻结参数

| 量 | 值 |
|---|---|
| 域 | 双周期，`Lx=6`，`Ly=H=1` |
| `Δp` | `H/20, H/40, H/80` → 0.05, 0.025, 0.0125 |
| ρ₀ | 1 |
| μ | 0.1（ν = 0.1） |
| 初场 | `u_x = U₀ sin(k y)`，`U₀=1`，`k=2π/H`，`u_y=0` |
| 算子 | `VelocityGradient`（LGC）→ `div[μ(G+Gᵀ)]`（`--viscous-form=velgrad`） |
| 解析对比量 | `a_x,exact = −ν k² U₀ sin(k y)` |

### 1.2 如何运行（当前仓库）

入口在 `extra_source_and_tests`（不改 `src/`）：

```bash
ROOT=/home/ubuntu/worktrees/Ophelie-software
BUILD=$ROOT/build-rushton
cmake --build "$BUILD" --target test_2d_ophelie_verify_interior_viscous_spatial_order -j
BIN=$BUILD/tests/extra_source_and_tests/2d_examples/test_2d_ophelie_verify_interior_viscous_spatial_order/bin/test_2d_ophelie_verify_interior_viscous_spatial_order

OUT=$ROOT/docs/ophelie/tests/second-order/verify_interior_viscous_order/data
"$BIN" --levels=20,40,80 --out-dir="$OUT" --write-particles
```

已交付的甲方包内已有冻结 CSV，**不必重跑求解器**即可复算：

```bash
cd $ROOT/docs/ophelie/tests/second-order/verify_interior_viscous_order
python3 recompute_order.py
python3 recompute_order.py --from-particles   # 可选
```

### 1.3 应记录 / 软件化后应输出的数据

**每档分辨率必须输出：**

| 输出 | 字段 / 内容 | 用途 |
|---|---|---|
| `metrics.csv`（汇总表，可追加） | `dp_div, dp_m, n_particles, E_avisc_volume, nu, k, U0, viscous_form, case` | 主验收表 |
| `particles_dp{N}.csv` | `id,x,y,volume,ux,a_visc_x,a_visc_exact_x` | 独立重算 E、抽检 |

**软件 UI / 报告建议额外展示（可由 metrics 派生）：**

- 各档 `E_avisc_volume`  
- 相邻观测阶 `p_20→40`、`p_40→80`  
- 三档拟合斜率 `fit_slope_logE_vs_logdp`  
- 冻结参数快照（ρ₀、μ、U₀、k、域尺寸、算子名 `velgrad`）  
- 判定：`fit ∈ [1.8, 2.2]` 且误差随加密单调下降 → PASS / 否则 FAIL  

**不必作为定阶主证据输出：** VTP 动画、带壁 Poiseuille 剖面、时间历程。

### 1.4 跟什么对比

| 对比项 | 来源 |
|---|---|
| 数值 `a_visc_x` | 求解器粘性加速度（力 / 质量） |
| 解析 `a_visc_exact_x` | `−ν k² U₀ sin(k y)`，在同一粒子坐标上计算 |
| 误差定义 | `E = sqrt( Σ V (a−a_ex)² / Σ V a_ex² )` |
| 阶数 | `p = ln(E_c/E_f)/ln(Δp_c/Δp_f)`；拟合斜率对照 **2** |

---

## 2. 内域导热 · `verify_interior_heat_order`

### 2.1 物理与冻结参数

| 量 | 值 |
|---|---|
| 域 | 双周期方板，`L=1` |
| `Δp` | `L/20, L/40, L/80` |
| α | 0.1 |
| 初场 | `Phi = T0 + A cos(kx) cos(ky)`，`T0=300`，`A=10`，`k=2π/L` |
| 算子 | `DiffusionRelaxation<Inner<CorrectedKernelGradientInner>, IsotropicDiffusion>` |
| 解析对比量 | `dPhi/dt\|_exact = −2 α k² A cos(kx) cos(ky)` |

### 2.2 如何运行（当前仓库）

```bash
ROOT=/home/ubuntu/worktrees/Ophelie-software
BUILD=$ROOT/build-rushton
cmake --build "$BUILD" --target test_2d_ophelie_verify_interior_heat_spatial_order -j
BIN=$BUILD/tests/extra_source_and_tests/2d_examples/test_2d_ophelie_verify_interior_heat_spatial_order/bin/test_2d_ophelie_verify_interior_heat_spatial_order

OUT=$ROOT/docs/ophelie/tests/second-order/verify_interior_heat_order/data
"$BIN" --levels=20,40,80 --out-dir="$OUT" --write-particles
```

甲方复算：

```bash
cd $ROOT/docs/ophelie/tests/second-order/verify_interior_heat_order
python3 recompute_order.py
python3 recompute_order.py --from-particles
```

### 2.3 应记录 / 软件化后应输出的数据

**每档分辨率必须输出：**

| 输出 | 字段 / 内容 | 用途 |
|---|---|---|
| `metrics.csv` | `dp_div, dp_m, n_particles, E_dPhi_volume, alpha, k, A, T0, case` | 主验收表 |
| `particles_dp{N}.csv` | `id,x,y,volume,Phi,dPhi_dt,dPhi_dt_exact` | 独立重算 E |
| `summary.json`（可选） | `fit_slope_logE_vs_logdp`、算子名、范围声明 | 报告摘要 |

**软件 UI / 报告建议额外展示：**

- 各档 `E_dPhi_volume`、相邻阶、拟合斜率  
- 冻结参数（α、A、T0、k、L）  
- 同样用 **1.8–2.2** 带判定 PASS/FAIL  

**不必作为定阶主证据：** 长时间 Fo 推进场、带壁 Neumann 结果。

### 2.4 跟什么对比

| 对比项 | 来源 |
|---|---|
| 数值 `dPhi_dt` | 扩散算子写出的 `PhiChangeRate` |
| 解析 `dPhi_dt_exact` | `−2 α k² A cos(kx) cos(ky)` |
| 误差定义 | `E = sqrt( Σ V (d−d_ex)² / Σ V d_ex² )` |
| 阶数 | 同粘性；对照 **2** |

---

## 3. 做成软件后的统一输出约定（建议）

两个 case 共用同一报告骨架，仅字段名不同：

```text
<run_id>/
  parameters.json          # 冻结参数全文
  metrics.csv              # 三档主表（必须）
  particles_dp20.csv       # 可选但建议保留，便于第三方复算
  particles_dp40.csv
  particles_dp80.csv
  summary.json             # fit_slope、p_to_next、pass/fail
```

`summary.json` 最小字段：

```json
{
  "case_id": "verify_interior_viscous_order",
  "E": {"20": 0.0, "40": 0.0, "80": 0.0},
  "observed_order": {"20_40": 0.0, "40_80": 0.0},
  "fit_slope_logE_vs_logdp": 0.0,
  "acceptance_band": [1.8, 2.2],
  "pass": true
}
```

第三方只需 `metrics.csv` + `recompute_order.py`（或等价脚本）即可复核，不必安装 SPHinXsys。

---

## 4. 范围声明（对甲方口径）

两例只证明：**完整核支撑、无固壁截断**时，所选内域粘性 / 导热算子对光滑解析模态达到近二阶。  
**不**声称带壁 Poiseuille 或带壁导热全场已达二阶。
