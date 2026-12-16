# 专项算例菜单

与主工况（自然对流 / 机械搅拌）分开。本批**不含** Rushton Si1000（仍延期）。

## 菜单 ↔ 示例 ↔ 二进制

| UI 标签 | `examples/validation/…` | `binary_key` | 默认指标 |
|---|---|---|---|
| 冷坩埚搅拌 EM | `french_stirring_em/` | `val_french_stir` | Qmax vs `6.64e6` ≤7%（验收≈6.7%；primary=em_particles） |
| TEAM7 A-phi | `team7_aphi/` | `val_team7` | A2–B2 测线 Bz，0°，x=0…288 mm / 18 mm 共 17 点，相对 L2 ≤10%（R_PE_4） |
| 圆柱趋肤 | `analytic_cylinder/` | `val_cylinder` | `passed`（J_rel≤5% 等） |
| 方腔自然对流 | `dvd_cavity/` | `val_dvd` | Nu 5% / U·V 10%（`--dvd-exact`） |
| 方腔加热 | `cavity_heating/` | `val_dvd` | Nu≈1（`--thermal-1d`） |
| Zheng 共轭换热 | `zheng_fig12/` | `val_zheng` | 离线剖面对比 ≤10% |
| 内域粘性二阶 | `order_viscous/` | `val_order_viscous` | `fit_slope ∈ [1.8,2.2]` |
| 内域导热二阶 | `order_heat/` | `val_order_heat` | `fit_slope ∈ [1.8,2.2]` |
| FZG 机械搅拌速度 | `fzg_typec_piv/` | `val_fzg` | 小轮 V/Vt 相对 L2 ≤7%（目标≈5.9%；逐点部分偏置） |

主工况仍用：

- `examples/natural-convection/`（`nc_run` 已导出 LorentzForceMag / CurrentDensityRms）
- `examples/mechanical-stirring/`

## 输出与界面

每个算例写入当前项目 `runs/<时间戳>/`：

| 文件 | 内容 |
|---|---|
| `validation_report.json` | 对比量、目标/参考值、计算值、误差、passed |
| `monitor_timeseries.csv` | 运行中时间步 / 残差 / Qmax 等 |
| `metrics/` | 案列明细（如 four_l2、qmax_acceptance） |
| `frames/*.vtp` | 若求解器写出 VTP，后处理可着色 |

顶栏第二下拉为 **算例**（不强调「验证」）。切到专项算例时参数面板只读（灰掉）。

## 运行方式

```bash
coldcrucible-solver validate --config docs/ophelie/software/linux_src/examples/validation/<folder>/case.json
coldcrucible-solver prepare --config …/case.json --output /tmp/val_prep
coldcrucible-solver run --config …/case.json --prepared /tmp/val_prep --output /tmp/val_run
```

## 延期

- Rushton Si1000
