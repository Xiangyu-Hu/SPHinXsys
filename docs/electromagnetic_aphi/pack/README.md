# TEAM7 A–φ 资料包（`docs/electromagnetic_aphi/pack`）

本目录为 **2026-11-28/29 诊断轮交付 + 旧验证包** 的分类归档，也是下一轮计划
[`docs/plans/APHI_TEAM7_NEXT_ROUND_CURSOR_PLAN_2026-11-29.md`](docs/plans/APHI_TEAM7_NEXT_ROUND_CURSOR_PLAN_2026-11-29.md)
的默认输入根目录。

## 目录分类

| 路径 | 内容 |
| --- | --- |
| **`diagnostics/`** | 本轮完整诊断树：SUMMARY、记分板、case_matrix、分波 FINDINGS、`run_wave*.sh`、`scripts/`、`logs/`、`reports/` |
| **`code/diff/`** | `round_diagnostics_against_HEAD.patch`（相对当前 HEAD 的诊断补丁） |
| **`code/modified/`** | 改动文件完整副本（保持仓库相对路径） |
| **`code/new_tests/`** | §3 常量 A、§4 注入平板新增测试源码 |
| **`code/prior_2026-11-28/`** | 更早 validation pack 的 code |
| **`git/`** | 打包时分支、SHA、status、diffstat、freeze 元数据 |
| **`docs/plans/`** | 诊断计划 + **下一轮 Cursor 计划** |
| **`docs/round_2026-11-29/`** | 原 delivery README/MANIFEST |
| **`docs/prior_2026-11-28/`** | 旧 pack 文档 |
| **`results/prior_2026-11-28/`** | 旧验证结果与 reload 元数据 |
| **`scripts/prior_2026-11-28/`** | 旧脚本 |
| **`validation_scratch/`** | 早期 validation 小日志 |
| **`archives/`** | `*.tar.gz` 原压缩包 |
| **`prior_pack_meta/`** | 旧 pack 根级 README/MANIFEST/git_*.txt |

## 冻结结论（入口）

- 记分板：`diagnostics/RESULTS_SCOREBOARD.md`
- 汇总：`diagnostics/SUMMARY.md`
- 冻结配置：`multires_legacy_dp3_l2`，`fine_band=0.08` → A1–B1 ≈ **10.1% / 8.1%**
- 复现脚本：`diagnostics/run_wave7_0deg_C_fb08.sh`、`diagnostics/run_wave10_source_fb08.sh`
- 参照报告：`diagnostics/reports/W7_0deg/dp3_l2_fb08/`、`diagnostics/reports/W10_source/`

## 下一轮（P1–P3 / R0–R4）

见 `docs/plans/APHI_TEAM7_NEXT_ROUND_CURSOR_PLAN_2026-11-29.md`。  
计划中的包内路径（`git/`、`code/diff/...`、`diagnostics/...`）均相对 **本 `pack/` 根目录**。

## 不含

- `build/` 与大型粒子 reload XML（按脚本再生）
- Stage10 历史长文仍留在 `docs/electromagnetic_aphi/` 根下

## 下一轮工作区（已冻结 2026-11-29）

- 冻结结论：[`next_round/FREEZE_ROUND_2026-11-29.md`](next_round/FREEZE_ROUND_2026-11-29.md)
- 短汇总：[`next_round/SUMMARY.md`](next_round/SUMMARY.md)
- 代码清单：[`next_round/CODE_INVENTORY.md`](next_round/CODE_INVENTORY.md)
- 清单：[`next_round/MANIFEST_ROUND.txt`](next_round/MANIFEST_ROUND.txt)
- 归档：[`archives/team7_aphi_next_round_freeze_2026-11-29.tar.gz`](archives/team7_aphi_next_round_freeze_2026-11-29.tar.gz)

**生产最佳仍为 fb08 max≈10.2%；四项 ≤10% 未达成。**
