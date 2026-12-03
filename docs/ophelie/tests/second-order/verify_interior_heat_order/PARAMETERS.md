# KEEP · 内域导热算子 · 二阶验证参数（供甲方复算）

**标记：`KEEP`（最终交付之一）**

**验证对象**：单一物质各向同性扩散的 **内域** 离散  
`DiffusionRelaxation<Inner<CorrectedKernelGradientInner>, IsotropicDiffusion>`  
**不含固壁**；不替代带壁绝热方板全场定阶。

## 冻结参数

| 量 | 值 |
|---|---|
| 域 | 双周期方板，`L=1` |
| 粒距 | `Δp = L/20, L/40, L/80`（即 0.05, 0.025, 0.0125） |
| α | 0.1 |
| 初场 | `Phi = T0 + A cos(kx) cos(ky)`，`T0=300`，`A=10`，`k=2π/L` |
| 解析变化率 | `dPhi/dt\|_exact = −2 α k² A cos(kx) cos(ky)` |
| 算子 | t=0 一次算子（无时间推进） |
| 误差 | 体积加权相对 L₂：`E = sqrt( Σ V_i (d_i−d_ex)² / Σ V_i d_ex² )` |
| 定阶 | `p = ln(E_coarse/E_fine)/ln(Δp_coarse/Δp_fine)`；三档 `log E`–`log Δp` 拟合斜率 |

## 交付文件

| 文件 | 用途 |
|---|---|
| `data/metrics.csv` | 各档 `E_dPhi_volume`（主表） |
| `data/particles_dp*.csv` | 逐粒子 `dPhi_dt` / `dPhi_dt_exact`（可独立重算 E） |
| `recompute_order.py` | 无求解器依赖的定阶复算（含 Δp² 自检） |

## 复算命令

```bash
python3 recompute_order.py
python3 recompute_order.py --from-particles   # 可选：从粒子 CSV 重算 E
```

## 范围声明

本包只证明：**在完整核支撑、无固壁截断时**，所选导热离散对双周期余弦场达到近二阶。  
带壁绝热方板（Neumann / Dirichlet 迹）全场定阶需另案；既有带壁路径尚未达到同等结论。
