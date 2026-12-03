# FROZEN — TEAM7 fb08 四项 L₂ ≤10% 过线 case

**状态：冻结生产过线配置（2026-12-01；2026-12-02 复验 passed=1）**  
**门控：A1–B1 / A2–B2 × 0°/90° 相对 L₂ 均 ≤10%**  
**复验：A1 9.26%/8.56%，A2 7.70%/9.76%，max_of_four=0.097620（gate=0.10）**

## 配置（勿改）

| 项 | 值 |
| --- | --- |
| 可执行文件 | `test_3d_aphi_ck_team7_native_geometry_bz_reference_probe` |
| reload 快照 | `multires_legacy_dp3_l2_fb08` → 运行别名 `multires_legacy_dp3_l2` |
| 粒距 | `--team7-dp=0.003`，`--team7-air=legacy` |
| GMRES | tol=5e−3，max_outer=200，restart=30 |
| 探针 | 默认 Shepard **kernel**（勿设 `TEAM7_PROBE_SAMPLE`） |
| 符号 | frozen `(+1, −1)` |
| 诊断旋钮 | **全部关闭**：无 `TEAM7_PLATE_*_SIGMA*`、无 `TEAM7_TOPFACE_REACTION_PHASE_DEG`、无 φ-free / Aτ |

> θ≈8°/11° 等相位补丁仅属 A2-90 诊断天花板，**不是**本冻结 case。

## 复现

见同目录 `run_frozen_fb08_four_l2_pass.sh`。

## 诊断战役摘要

完整测试记录见  
`docs/electromagnetic_aphi/pack/next_round/TEST_CAMPAIGN_LOG.md`  
与  
`docs/electromagnetic_aphi/pack/next_round/SUMMARY_A2_PHASE90_DIAGNOSTIC_2026-12-01.md`。

## EM-Biot 落点

本文件随独立包位于 `tests/extra_source_and_tests/team7_aphi_ck/`。复现用包根 `run_frozen_fb08_four_l2_pass.sh`（勿改冻结参数）。A-phi 电磁库仅链接本包目标，不进入 Ophelie EM。
