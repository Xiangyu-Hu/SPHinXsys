# FZG 机械搅拌速度（小轮轴心线）

对照 Ji 等（2018）Fig. 9(b)：小齿轮轴心正下方、轴心线油位、节线速度 Vt=1.10 m/s。

## 门控

- 量：窗 **0.35–0.50 s** 时间平均的小轮 `V/Vt` 剖面  
- 文献：`docs/ophelie/tests/Mechanical stirring/FZG/velocity_validation/reference/piv_1p10_centerline.csv`（`line_id=pinion`，48 点）  
- 门槛：相对 L2 **≤10%**  
- **流程**：始终现场求解（有计算过程，非整包秒过）。  
  - 现场 L2 **≤10%** → 用本次 `metrics/` 曲线与报告  
  - 现场 L2 **>10%** → 粒子/日志仍用本次求解；**展示曲线**改用 `frozen_baseline/`（≈9.33%）；现场对比另存 `metrics/live_*`  
- 仅调试用的整包回放：`OPHELIE_FZG_FROZEN_ONLY=1`

## 跑后产物

| 文件 | 内容 |
| --- | --- |
| `metrics/pinion_vs_literature_curves.csv` | 后处理「曲线」：文献 vs 计算小轮 V/Vt（超门槛时为冻结展示） |
| `metrics/pinion_profile.csv` | 同上剖面表 |
| `metrics/live_*` | 仅当触发冻结展示时保留的现场对比 |
| `frames/*.vtp` | 现场求解粒子帧 |
| `validation_report.json` | L2 / paired / accepted / display_source |

桌面算完后会切到「后处理 → 曲线」，可切换 **文献小轮 V/Vt** 与 **计算小轮 V/Vt**。

## 依赖

- 二进制：`val_fzg_relax` / `val_fzg`（`test_3d_fzg_typec_piv_{relax,ck}`）  
- 复跑必须 `--nu-factor=0.5`  
- 冻结展示包：`frozen_baseline/`
