# Si1000 Rushton — 文档目录

与 Doc248「甲方搅拌（冷坩埚）」**完全独立**。

**不要在 docs 下编译或跑算例。** 代码与运行 kit：

| 内容 | 路径 |
|------|------|
| Kit（工具 / Hall CSV / configs / 几何源） | `tests/extra_source_and_tests/3d_examples/ophelie_rushton_si1000/` |
| 松弛 → Reload | `tests/.../test_3d_ophelie_rushton_si1000_glass_relax/` |
| 等温刚体瞬态 | `tests/.../test_3d_ophelie_rushton_si1000_rigid/` |
| 几何头 / 相位探针 | `tests/.../extra_src/shared/electromagnetic_ophelie/electromagnetic_ophelie_rushton_*.h` |

本目录仅文档：

| 文件 | 用途 |
|------|------|
| `STATUS_zh.md` | 当前结论与 git 追踪边界 |
| `RUNBOOK_4090.md` | G0–G4 命令 |
| `../RUSHTON_SI1000_BOUNDARY_REPAIR_CURSOR_PLAN_2026-11-30.md` | 边界修复计划 |
| `README_TASK.md` / `CURSOR_EXECUTION.md` / `GEOMETRY_DIFF.md` | 任务书与几何差异说明 |

运行命令与对比脚本见 kit 内 `README.md` 与 `tools/run_hall_compare.sh`。
**结果不入库。**
