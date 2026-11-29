# P2 自由绝缘离散审计（起步）

约定：`e^{+iωt}`，`J=−σ(∇φ+iωA)`，自由面 `∂n φ = −iω A·n`（即 `J·n=0`）。

## 现状（代码）

| 组件 | 位置 | 观察 |
| --- | --- | --- |
| φ Laplace（σ 权重） | `aphi_assemble_lhs_debug_ck` → `AphiPairwiseLaplaceCK` Inner/Contact | **仅有邻居对**；缺外邻居时无显式边界积分 |
| φ 规范罚 | `use_phi_gauge_penalty` | 体罚，非绝缘 Neumann |
| A–φ 耦合 | `div_sigma_a_coupling` / GradPhi | 体内 |
| J 重构 | joule / `AphiComputeScalarPhiGradientCK` | **后处理**；`TEAM7_PLATE_JN` 只做壳层统计 |
| §3 常量 A | `test_3d_aphi_ck_const_a_insulator_phi` | 注释写明：**未做 RHS=0 的自由绝缘求解**（无表面通量 API） |

推断：现有 SPH 截断邻域对均匀介质近似“自然”零通量，但 **非齐次项 `−iω A·n` 未进入 φ 方程**；常量 A 时体内 `div(σA)=0`，绝缘全靠表面，故壳层 ~20% 残流与缺边界项一致。

## 最小实现方向（下一步编码）

1. 识别导体自由面粒子（无空气接触 or 几何法向）。  
2. 在 φ 方程加入与现有 pair 权相容的边界贡献，使 `∂nφ + iω A·n = 0`（复）。  
3. A 未知时边界项进入耦合算子；保留 φ 常数零空间处理。  
4. 回归：扩展 `const_a_insulator_phi` 增加 Track-3（RHS=0 真求解），壳层目标 ≪20.8%。  
5. 再挂 TEAM7 板面 `J·n` 分区（已有后处理骨架）。

**对照**：先保留原装配；新项用编译开关或 env 打开。
