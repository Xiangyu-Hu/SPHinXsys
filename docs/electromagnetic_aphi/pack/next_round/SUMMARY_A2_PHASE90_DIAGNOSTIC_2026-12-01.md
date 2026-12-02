# TEAM7 A2–B2 90° 诊断收束（A2S0–S16）｜2026-12-01

## 冻结基线

- 快照 `multires_legacy_dp3_l2_fb08`；Contact A–φ GMRES；读出 Shepard curl(A)。
- E2 / 本轮 baseline：四项 ≤10%，max₄≈**9.76%**；A2@126/144/162≈**0.86 / 1.03 / 1.08**（实验 **1.03 / 1.18 / 1.18**）。

## 已排除

| 族 | 结论 |
| --- | --- |
| 探针 / curl | S1：三种读出同向欠幅 |
| plate1.5 / Jn / Aτ / 界面 A 惩罚 | 先前轮次否决 |
| 全局 / 顶壳 / 深度 / 零和 σ | S7–S13：σ↓ 可抬 A2 但 A1 先破或饱和；top↑ 自洽有害 |
| ∇φ / div(σA) 关耦合 | S9：∇φ 必需；关掉更差 |
| 相位×bulk σ 组合 | S16：一律破 A1 |

## 成立的诊断

| 证据 | 内容 |
| --- | --- |
| S4/S8 CPU | face_top **+15°** 或虚部×1.27 闭合 **BS 归因** gap |
| S14–S15 GPU | 顶面 reaction `iωσ e^{iθ}A`：**+θ 抬 A2、−θ 压低**（curl(A) 正式口径） |
| 门控天花板 | **θ≈8°**：max₄≈**9.26%**；**θ≈11°**：A2≈**0.92/1.10/1.16**，max₄≈**9.76%** |
| 破门界 | θ≥12° 或相位+bulk σ↓ → A1 90° >10% |

## 冻结诊断配置（非生产默认）

```bash
# 最优 max₄
export TEAM7_TOPFACE_REACTION_PHASE_DEG=8
export TEAM7_PLATE_TOPFACE_SHELL_M=0.0015

# 或：门控内最贴 A2 焦点
export TEAM7_TOPFACE_REACTION_PHASE_DEG=11
export TEAM7_PLATE_TOPFACE_SHELL_M=0.0015
```

默认生产仍 **θ=0**（E2 过线）。θ 补丁仅作相位滞后诊断，**不是**最终物理修复。

## 剩余问题（下一研究刀）

顶面感应相对实验约滞后 **8–11°**（自洽）；再拧材料/相位旋钮会先伤 A1。候选物理根因：

1. 导体自由表面 SPH 核截断 → Laplacian / reaction 相位误差  
2. 板–气 Contact 取样导致顶面 A 相位偏置（S5 有 \|A\| 跳变，S6 否决通用连续惩罚）  
3. 趋肤层厚度方向离散不足（δ≈12 mm，dp=3 mm，但表面一侧邻居缺失）

建议：先做 **小系统表面相位 MMS / 解析趋肤平板**（可复现 +θ 等效误差），再决定是否上表面核修正；不要再扫 TEAM7 σ/θ。

## 关键报告

逐步 GPU 报告在 `reports/A2S*/`（git 忽略）。分步 NOTES 已合并入本文与 `TEST_CAMPAIGN_LOG.md`。  
生产过线冻结：`tests/.../test_3d_aphi_ck_team7_native_geometry_bz_reference_probe/FROZEN_FB08_FOUR_L2_PASS.md`。
