# Cursor 执行卡 — TEAM7 冻结后推进（4090）

读完本文件 + `HANDOFF_4090_2026-11-29.md` 即可接着干。不要改计划正文 `APHI_TEAM7_POST_FREEZE_CURSOR_PLAN_*.md`，除非用户要求打包。

## 目标

同一配置下 TEAM7 **A1–B1 / A2–B2 × 0°/90°** 四项相对 L₂ **均 ≤10%**，可复跑。

## 已完成（勿重复）

| 项 | 结论 | 证据 |
| --- | --- | --- |
| R0 fb08 | max L₂ ≈10.24%，生产基线 | `baselines/R0_fb08/` |
| R0T / 自由绝缘直挂 / 板 1.5 mm | 否决为杠杆 | `FREEZE_ROUND_*.md` |
| A-V1 | 真空 vs BS ~10.7–11.5% | `baselines/A_source_curl/` |
| A-V2 | curl(A_BS)~1.8–1.9% → **不是 curl 问题** | 同上 |
| C0/C0b | `‖b−L(A_tot)‖/‖b‖~0.25%` 代数 OK；真空 A_src **无 TEAM7 增益** | `baselines/C0b/` |

## 下一步（立即做）

### 1. 环境

- 分支：`feature/electromagnetic`
- GPU：`ONEAPI_DEVICE_SELECTOR=cuda:gpu` + oneAPI setvars
- **必须**有 fb08 reload（不在 git）：  
  `build/.../particle_generation_em/bin/reload_cases/multires_legacy_dp3_l2_fb08`  
  从 3090 机器拷贝或按几何再生后核对粒子数（空气 ~2817478）

### 2. 跑 C1

```bash
source /opt/intel/oneapi/setvars.sh
export ONEAPI_DEVICE_SELECTOR=cuda:gpu
cd <repo>/build
cmake --build . --target test_3d_aphi_ck_team7_native_source_induction_c0 -j
bash ../docs/electromagnetic_aphi/pack/next_round/run_C1_bs_source_induction.sh
```

入口：`TEAM7_C1_BS_ASRC=1` → `aphi_team7_source_induction_split_c1_helpers.h`  
默认近场 BS（`TEAM7_C1_BS_NEAR_ONLY=1`，margin 0.12 m）。

### 3. 如何判定

- 日志：`team7_c1_bs_fill`、`team7_c1_split`
- `c1_summary.csv` 的 `four_max_profile_rel` 与 **R0/mono ~10.4%** 比
- 用 `baselines/reference/` + `scripts/report_four_l2.py` 对 split 探针复算
- 同时看 `split_total_resid_over_rhs`（应小）

### 4. 分支逻辑

1. **C1 `four_max` 明显低于 ~10.4% 且残差健康** → 保留 C1；可收紧 GMRES / 加大 BS margin；记入 baselines  
2. **C1 无改善或发散** → 不要死磕真空分裂；按 POST_FREEZE 计划转 **B**（板—空气接触小系统）或评估全空气 BS 成本  
3. **用户要打包** → 更新 `HANDOFF_*.md` / `baselines/`，大 logs/reports 仍不进 git

## 口径（勿改）

- 测线：A1 y=0.072 z=0.034；A2 y=0.144 z=0.034；x=0…288 mm，17 点  
- 符号：`(sign_bz_real, sign_bz_imag)=(1,-1)`  
- `TEAM7_PHI_FREE_INSULATION=0`  
- 参考：`baselines/reference/TEAM7_Bz_*_reference_mT.csv`（与测试树 `reference_data/team7` 一致）

## 关键代码提示

- GMRES apply 覆盖里 **options/material 按值捕获**（修悬空）；勿改回引用捕获  
- C0 与 C1 共用测试二进制 `test_3d_aphi_ck_team7_native_source_induction_c0`  
- 简体中文回复用户；有 GPU 时给编译运行命令，用户跑完说「跑完了」再读日志继续
