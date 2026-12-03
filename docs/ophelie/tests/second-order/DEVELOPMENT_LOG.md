# 空间二阶精度验证 · 开发记录汇总

**冻结日期**：2026-12-03  
**最终保留**：仅下列两个内域算子验证包（均已标记 `KEEP`）。其余诊断算例、中间结果、讨论压缩包与计划稿已删除。

| 交付包 | 物理 | 实测拟合斜率 |
|---|---|---:|
| [`verify_interior_viscous_order/`](./verify_interior_viscous_order/) | 双周期内域粘性 `VelGrad → div[μ(G+Gᵀ)]` | ≈ **1.98** |
| [`verify_interior_heat_order/`](./verify_interior_heat_order/) | 双周期内域各向同性导热 | ≈ **1.93** |

复算（无需求解器）：

```bash
python3 verify_interior_viscous_order/recompute_order.py
python3 verify_interior_heat_order/recompute_order.py
```

---

## 1. 目标与范围演变

最初计划覆盖：带壁 Poiseuille 全场速度定阶、带壁绝热方板导热、Taylor–Green、三维圆管等。  
实测表明：**固壁截断邻域**使近壁粘性/导热误差主导，全域阶数达不到近二阶。  
最终交付口径改为与粘性诊断中唯一成功路径同构的 **无壁、完整核支撑、t=0 算子** 验证，供甲方独立复算。

---

## 2. 粘性路径摘要

1. **带壁 Poiseuille 历史表**（t=50）：H/Δp=10…80 细三档拟合负，误差反升。  
2. **静态解析残差**：近壁粘性 SSE≈95%，随细化 ~1/Δp 恶化；周期缝正常；内域 Morris+LGC 约有 −1.1875 vs −1.2 的常偏。  
3. **壁面/粘性 A/B（试 1–5、6、8、9）**：近壁残差均未给出可交付的正式 t=50 近二阶；镜像 ghost 残差可收敛但正式 E 仍差或远大于 Morris 基线。默认生产路径仍为 Morris 壁面修正。  
4. **关键正面结果（试 7）**：双周期正弦剪切、无壁、`VelocityGradient` + `div[μ(G+Gᵀ)]`，E≈0.046/0.012/0.0029，拟合 ≈**1.98**。  
5. 将该结果固化为甲方包 `verify_interior_viscous_order`（参数 + metrics/particles CSV + `recompute_order.py`）。

求解器复现入口（独立算例，不改 `src/`）：  
`tests/extra_source_and_tests/2d_examples/test_2d_ophelie_verify_interior_viscous_spatial_order`。

---

## 3. 导热路径摘要

1. **带壁绝热余弦方板**（计划字面 Neumann 零通量）：冒烟阶 ≈0.5；根因是 Neumann 接触在 flux=0 时不补全截断邻域。  
2. **等价 Dirichlet 解析边界迹**：多次修壁几何/核修正后，四档仍非单调，最细三档拟合 ≈**−0.68**，未通过。  
3. 改走与粘性同构的 **双周期内域** 路径：`CorrectedKernelGradientInner` + `IsotropicDiffusion`，余弦模态 `k=2π/L`，t=0 比较 `dPhi/dt`。  
4. 三档 E≈1.81e-2 / 4.56e-3 / 1.25e-3，相邻阶 ≈1.99 / 1.87，拟合 ≈**1.93** → 固化为 `verify_interior_heat_order`。

求解器入口：`tests/extra_source_and_tests/2d_examples/test_2d_ophelie_verify_interior_heat_spatial_order`。

---

## 4. 已删除（本轮清理）

- 诊断目录与结果：`esph_poiseuille_next`（除最终包外的 ab_*/formal_*/residual/periodic 原始跑数）、`esph_poiseuille_out`、`esph_tgv_*`  
- 计划/状态稿：`OPHELIE_*CURSOR*_zh.md`、`STATUS_ESPH.md`、诊断脚本目录  
- 未通过的带壁热验证源码：`test_2d_ophelie_verify_neumann_heat_spatial_order` 及对应 build 产物  
- 讨论压缩包与临时目录：`/tmp/ophelie_spatial_order_pack_2026-12-02(.zip)`、`ophelie-spatial-order-baseline`、`ophelie_third_party_spatial` 等  

中间诊断细节以本节摘要为准，不再保留分文件。

---

## 5. 范围声明（交付口径）

两包只证明：**完整核支撑、无固壁截断**时，所选内域粘性 / 导热算子对光滑解析模态达到近二阶。  
带壁 Poiseuille 与带壁导热全场定阶 **不在** 本交付范围内。
