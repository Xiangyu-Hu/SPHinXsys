# 下一轮冻结打包（2026-11-29）

**目标**：四项 L₂（A1/A2 × 0°/90°）≤10%。  
**结论**：**未达成**。生产冻结配置仍为 **fb08**（`multires_legacy_dp3_l2` / `fine_band=0.08`），**max of four ≈ 10.2–10.3%**。  
**基线 SHA**：`e148e2492` + 本轮工作区改动（见 `CODE_INVENTORY.md` / 归档 tar）。

---

## 1. 一句话结论

主杠杆（容差、自由绝缘直挂、板独立 1.5 mm、板核 h 对齐）已用尽或否决；差距约 **0.2–0.3 pt**，P1 显示同 J 真空 vs 粒子 BS 已有 **~10.7%** 地板——当前瓶颈更像空气/B 重构与外边界，而非板分辨率或 GMRES 容差。

---

## 2. 结果记分板

| ID | 内容 | 状态 | 关键数字 |
| --- | --- | --- | --- |
| **R0** | 复现 fb08 | **冻结最佳** | max L₂ **10.24%**（A1 10.19/8.00；A2 8.99/10.24） |
| **R0T** | GMRES tol→1e-3 | 否决为杠杆 | 相对 R0 互差 ≪0.2% |
| **P1** | 真空同 J vs 粒子 BS | 地板证据 | A–φ 真空 vs 粒子 BS **~10.7%** |
| **P2 盒子** | const-A 自由绝缘 Neumann | **通过** | α≈0.99，`w=1/h` |
| **R2 TEAM7** | 同上直挂 TEAM7 | **否决** | max L₂ 10%→**88%**，焦耳熄灭 |
| **P3 平板** | 19 mm 谐波 Ay BVP | **通过** | Bx 14.5→7.9→**2.4%** @ 6/3/1.5 mm |
| **R3** | 板 dp 3→1.5 mm | **失败** | true_rel 0.29；L₂~100%；joule 5.19→0.03 |
| **R3 diag** | 接触普查 | **定性** | plate→air nb 10→2；air near 9→74 |
| **R3b** | 板 h 对齐空气细带 | **失败** | nb 恢复~12，joule 仅 0.095；L₂~99% |
| **目标** | 四项 ≤10% | **未达成** | 最佳仍 fb08 ~10.2% |

### 冻结生产配置

| 项 | 值 |
| --- | --- |
| reload | `reload_cases/multires_legacy_dp3_l2_fb08` → 发布 id `multires_legacy_dp3_l2` |
| dp / MR | dp=3 mm，air levels=2，fine_band=0.08 m |
| GMRES | tol=5e-3，max_outer=200（R0T 证明收紧无收益） |
| `TEAM7_PHI_FREE_INSULATION` | **关** |
| `--team7-dp-plate` 细于 dp | **勿作生产路径** |

参照四项（R0 包内）：`reports/R0_fb08/four_l2.txt`  
复现脚本：`run_R0_reproduce_fb08.sh`

---

## 3. 分项摘要与证据路径

### R0 / R0T / P1

- 纪要：`P1_R0_FINDINGS.md`
- 报告：`reports/R0_fb08/`、`reports/R0T_fb08_tight/`、`reports/P1_source/`
- 日志：`logs/p3_R0_fb08.log`、`logs/p3_R0T_fb08_tight.log`、`logs/p2_P1_fb08_vacuum_export.log`
- 要点：求解容差非瓶颈；同离散源权威对照为粒子 Biot–Savart，真空系统偏高 ~10–11%。

### P2 / R2（自由绝缘）

- 纪要：`P2_CONST_A_FINDINGS.md`、`P2_DISCRETE_AUDIT.md`
- 报告：`reports/P2_const_a/`、`reports/R2_fb08_free_insulation/`
- 代码：`aphi_free_insulation_neumann_helpers.h`；测试 `test_3d_aphi_ck_const_a_insulator_phi`
- 要点：单导体盒子成立；TEAM7 接触多体直挂否决。

### P3（理想平板）

- 纪要：`P3_SLAB_SOLVE_FINDINGS.md`
- 报告：`reports/P3_slab_solve/matrix.csv`
- 代码：`aphi_slab_harmonic_helpers.h`；测试 `test_3d_aphi_ck_slab_harmonic_solve_ay`
- 要点：完整 BVP 成立；Bx 误差主因 curl/分辨率。

### R3 / R3b（板独立加密）

- 纪要：`P3_PLATE_DP_R3_NOTES.md`
- 报告：`reports/R3_plate_refine/`、`reports/R3_plate1p5_diagnose/`、`reports/R3b_plate_h_match/`
- 关键对照：`reports/R3b_plate_h_match/COMPARE.txt`
- 代码：`--team7-dp-plate`、`TEAM7_PLATE_H_MATCH_AIR`、`TEAM7_CONTACT_CENSUS`
- 要点：接触为源侧 `h` 搜索；邻居可修，感应/外场不可恢复。**停做盲跑 1.5 mm。**

---

## 4. 明确停做清单

1. 再收紧 TEAM7 GMRES tol 指望过 10%  
2. `TEAM7_PHI_FREE_INSULATION=1` 挂生产 TEAM7  
3. `--team7-dp-plate=0.0015` 盲跑 / 宣称精度提升  
4. 仅靠 `TEAM7_PLATE_H_MATCH_AIR` 期待板加密收益  
5. 在未改接触对称性或空气离散前，继续扫 fine_band / fb 变体冲 10%

---

## 5. 可选后续（需单独立项，非本包续跑）

| 优先级 | 方向 | 依据 |
| --- | --- | --- |
| A | 误差归因文档化（空气 curl / 外边界 / 探针） | P1 ~10.7% 地板 |
| B | 对称接触搜索（CutOff 含两侧 h） | R3/R3b 机制 |
| C | 空气侧加密或边界处理 | 与 P1 一致 |
| D | 板表面级 dyadic（非全局 dp_plate） | R3b 后仍开放但高成本 |

---

## 6. 本包内容索引

| 路径 | 说明 |
| --- | --- |
| `FREEZE_ROUND_2026-11-29.md` | 本文件 |
| `SUMMARY.md` | 短汇总 |
| `case_matrix.csv` | 状态机 |
| `SOURCE_MAP.md` / `CODE_INVENTORY.md` | 代码入口 |
| `MANIFEST_ROUND.txt` | 文件清单 |
| `reports/` | 全部数值结果 |
| `logs/` | 生成与 probe 日志 |
| `run_*.sh` / `scripts/` | 复现脚本 |
| 归档 tar | `../archives/team7_aphi_next_round_freeze_2026-11-29.tar.gz` |

不含：`build/`、大型 `*_rld.xml` reload（用脚本从 `particle_generation_em` 再生；fb08 快照留在构建树 `reload_cases/multires_legacy_dp3_l2_fb08`）。
