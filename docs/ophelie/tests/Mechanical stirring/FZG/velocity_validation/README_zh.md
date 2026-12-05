# FZG Type C 速度验证（保留档）

机械搅拌里保留的速度验证。对照 Ji 等（2018）Fig. 9(b) 小齿轮轴心正下方、轴心线油位、节线速度 1.10 m/s。大轮同一条算例里相对 L2 为 118%，对照表和叠图已删除。

## 这档

| 项目 | 值 |
| --- | --- |
| 几何 | V0。内腔 X=0.270 m，大轮轴心 (0.08925, 0.028, 0.090) m，小轮 (0.18075, 0.028, 0.090) m |
| 物性 | 密度 900 kg/m³，`--nu-factor=0.5`（ν=3.2×10⁻⁵ m²/s） |
| 粒距 | 1.2 mm，单相自由面，窗 0.35–0.50 s |
| 粒子数 | 油 737049，大轮 77169，小轮 34662，壁 432458 |

几何在 `tests/extra_source_and_tests/extra_src/shared/fzg_typec/fzg_typec_geometry.h`。STL 只放一份：`test_3d_fzg_typec_piv_ck/data/`。relax 从那里拷贝。复跑必须带 `--nu-factor=0.5`。

探针时间序列、Reload 和日志不入库。

## 文献点与本档小轮剖面

| 路径 | 内容 |
| --- | --- |
| `reference/piv_1p10_centerline.csv` | 文献读点。小轮是 `line_id=pinion` 的 48 点，`d_m` 从箱底起，`v_over_vt` 已除以 1.10 m/s |
| `result/pinion_profile.csv` | 同一批高度上，本档 0.35–0.50 s 的小轮 V/Vt |
| `result/pinion_vs_ji2018_fig9b.png` | 左：文献 Fig. 9(b)；右：本档小轮 |

小轮相对 L2 **9.33%**（48/48，过 10%）。低速段略快，约 38 mm 之后的齿顶上升段与实验重合。

## 软件菜单

桌面顶栏「算例」→ **FZG 机械搅拌速度**（`examples/validation/fzg_typec_piv/`）。跑后写小轮对比曲线与文献点到 `metrics/` 与 run 根目录，后处理曲线页可读。
