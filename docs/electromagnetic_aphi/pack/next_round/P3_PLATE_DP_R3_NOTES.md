# P3 板独立 dp + R3 实测

## 10% 目标

当前最佳仍是 **fb08 max≈10.24–10.36%**，**未进入稳定 ≤10%**。

## R3 对照（已跑）

| | plate N | true_rel | max L₂ | A1 0° peak |
| --- | --- | --- | --- | --- |
| fb08 板 3 mm | 49 582 | 0.005 | **10.36%** | 6.76 mT |
| 板 1.5 mm | **432 004** | **0.293**（未收敛） | **102%** | 2.57 mT |

生成侧 API 工作：`dp_plate=0.0015`，case `multires_legacy_dp3_l2_plate1p5`，线圈≈同、空气≈同。

**结论**：独立板加密在现接触/多分辨率栈上 **求解失败并外场崩溃**，不是“细化后误差变好”。不能据此宣称向 10% 推进。

可能原因：板/空气 2:1 间距接触核支撑、h_ratio 与 SPH 参考改为 1.5 mm 后的 MR 一致性、GMRES 在 8× 板粒子下未收敛。

## 分流

| 项 | 状态 |
| --- | --- |
| 板独立 dp API | 已接通（生成可用） |
| R3 物理增益 | **失败**；勿作默认路径 |
| 四项 ≤10% | **未达成**；最佳仍 fb08 ~10.2% |

## 可选下一步（非再盲跑 1.5 mm）

1. **诊断脚本**：`run_R3_plate1p5_diagnose.sh`（`TEAM7_CONTACT_CENSUS` + `TEAM7_SOLVE_AUDIT` + `TEAM7_PLATE_JN`，对照 fb08）  
2. 或板用 dyadic level（相对空气）而非改 SPH 全局参考（`sph_reference` 现被拉到 1.5 mm）  
3. 或接受 ~10.2% 为当前离散饱和，转文档/误差归因冻结

已有证据：plate1p5 `plate_joule`≈0.030 vs fb08≈5.19；`true_rel`≈0.29。

## R3 诊断结论（`R3_plate1p5_diagnose`，已跑）

| | fb08 3 mm | plate 1.5 mm |
| --- | --- | --- |
| sph_ref | 3 mm | **1.5 mm** |
| plate→air with_nb / nb_mean_nz | 34056 / **9.96** | 78141 / **2.07**（max 仅 6） |
| air→plate near nb_mean_nz | **8.81** | **73.9**（max 226） |
| plate_joule | 5.19 | **0.030**（~0.58%） |
| true_rel / max L₂ | 0.005 / 10.4% | **0.293 / 102%** |

根因不是“细化不够”，而是 **板/空气 2:1 接触极度不对称**：板侧邻居塌缩、空气侧邻居爆炸；感应焦耳几乎熄灭。接触 `CutOff`/`NeighborCriterion` 只按源粒子 `h`；板 `h_ref` 减半 → plate→air 邻居塌到 ~2。

## R3b（已跑）

`TEAM7_PLATE_H_MATCH_AIR`：板 `h_ref` 对齐空气细带（粒子仍 1.5 mm）。

| | fb08 | h_match ON | h_match OFF |
| --- | --- | --- | --- |
| plate_h_ref | 3.45 mm | **3.45 mm** | 1.73 mm |
| plate→air nb_mean_nz | 10.0 | **11.6** | 2.1 |
| plate_joule | 5.19 | **0.095** | 0.030 |
| true_rel / max L₂ | 0.005 / 10.3% | **0.286 / 98.6%** | 0.293 / 102% |

**结论**：h-match **修好了板侧接触邻居**，但感应仍几乎熄灭（焦耳仅 ~2% of fb08），GMRES 仍不收敛。空气侧仍因板 8× 密而 ~74 邻居；独立板加密路径仍不可用。生产配置继续冻结 **fb08 ~10.2%**。
