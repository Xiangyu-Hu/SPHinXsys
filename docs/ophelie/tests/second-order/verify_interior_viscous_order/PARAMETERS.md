# KEEP · 内域粘性算子 · 二阶验证参数（供甲方复算）

**标记：`KEEP`（最终交付之一）**

**验证对象**：拉格朗日 WCSPH **内域**粘性离散  
`VelocityGradient`（LGC）→ `div[μ(G+Gᵀ)]`  
**不含固壁**；不替代平行板 Poiseuille 全场定阶。

## 冻结参数

| 量 | 值 |
|---|---|
| 域 | 双周期矩形，`Lx=6`，`Ly=H=1` |
| 粒距 | `Δp = H/20, H/40, H/80`（即 0.05, 0.025, 0.0125） |
| ρ₀ | 1 |
| μ | 0.1（ν=0.1） |
| 初场 | `u_x = U₀ sin(k y)`，`U₀=1`，`k=2π/H`，`u_y=0` |
| 解析粘性加速度 | `a_x,exact = −ν k² U₀ sin(k y)` |
| 算子 | t=0 一次算子（无时间推进） |
| 误差 | 体积加权相对 L₂：`E = sqrt( Σ V_i (a_i−a_ex)² / Σ V_i a_ex² )` |
| 定阶 | `p = ln(E_coarse/E_fine)/ln(Δp_coarse/Δp_fine)`；三档 `log E`–`log Δp` 拟合斜率 |

## 交付文件

| 文件 | 用途 |
|---|---|
| `data/metrics.csv` | 各档 `E_avisc_volume`（主表） |
| `data/particles_dp*.csv` | 逐粒子 `a_visc_x` / `a_visc_exact_x`（可独立重算 E） |
| `recompute_order.py` | 无求解器依赖的定阶复算（含 Δp² 自检） |

## 复算命令

```bash
python3 recompute_order.py
python3 recompute_order.py --from-particles   # 可选：从粒子 CSV 重算 E
```

## 范围声明

本包只证明：**在完整核支撑、无固壁截断时**，所选粘性离散对正弦剪切场达到近二阶。  
固壁 Poiseuille 全场速度定阶需另案；当前带壁路径尚未达到同等结论。
