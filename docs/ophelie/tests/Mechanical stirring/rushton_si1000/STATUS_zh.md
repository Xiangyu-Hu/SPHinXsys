# Rushton Si1000 状态纪要（可入库）

更新日期：2026-12-01

## 目录边界

| 位置 | 内容 |
|------|------|
| `tests/.../ophelie_rushton_si1000/` | 工具、Hall CSV、configs、几何源、运行说明 |
| `tests/.../test_3d_ophelie_rushton_si1000_*` | 可执行算例 + `data/*.stl` |
| `tests/.../electromagnetic_ophelie_rushton_*.h` | 几何 / 相位探针 |
| **本 docs 目录** | 仅状态、runbook、任务书、计划 |

## 目标

Si1000（ρ=972，μ=1.0 Pa·s）六叶 Rushton，2400 rpm，名义 Re≈28。主验收：Hall 高度相位径向速度相对 L2 ≤10%（三半径）。

## 已确认事实

| 项 | 结论 |
|---|---|
| Hall 实验顶面 | 铝盖密封；液深 H=T |
| 首轮开杯失败 | 底面/挡板/顶面边界不全 → 长窗抽空，不可验收 |
| 边界修复后短/中窗 | 可稳定跑完；相位箱可填满；fallback=0 |
| 相对 Hall（0.5 s 窗，非正式最终） | 曲线有形、峰偏矮；相对 L2 仍明显高于 10%（数值 CSV **不入库**） |

## 当前数值设置（代码侧）

1. Wall：底 + 侧 + 四挡板  
2. Lid：罐顶自由滑移；默认 **freeboard=5 mm** + `FreeSurface`  
3. 默认 `--hydrostatic-ic`；可选 `--hydro-settle=`  
4. 相位导出禁止邻箱补齐  

## 仓库应追踪 / 不追踪

**追踪：** 上述 tests 算例与 kit、共享头文件、本目录 markdown、边界修复计划。

**不追踪：** `results/`、`output/`、`reload/`、`*.vtp`、monitor/summary/compare 产物、kit zip、PDF、SNAPSHOT、`build-rushton*`。

## 下一步（改进优先级）

1. 相位零点 / 采样窗核对  
2. freeboard 与 Hall 液深对齐对照  
3. 转子加密 0.25→0.20 mm（再动液体粒径）  
4. 顶面假设（空气层 vs 近接液）对照  

详细命令见 `RUNBOOK_4090.md` 与 kit `README.md`。建议在 4090 上跑长窗与加密。
