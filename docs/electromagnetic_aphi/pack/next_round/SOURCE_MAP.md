# 下一轮源码入口地图（相对仓库根）

记录于 2026-11-29 冻结；基线 SHA `e148e2492` + 本轮改动。详单见 `CODE_INVENTORY.md`。

| 角色 | 路径 |
| --- | --- |
| 粒子生成 / MR / fine_band / dp_plate | `tests/.../particle_generation_em/particle_generation_em.cpp` |
| 几何 CLI / reload / h_match | `.../diagnostics/aphi_team7_native_geometry_config.h` |
| Contact 求解、焦耳、reload 体 | `.../diagnostics/aphi_team7_native_reload_geometry_helpers.h` |
| 线圈源导出（P1） | `.../diagnostics/aphi_team7_native_coil_source_helpers.h` |
| Bz 探针 / SOLVE_AUDIT / CONTACT_CENSUS | `.../diagnostics/aphi_team7_native_bz_reference_probe_helpers.h` |
| A-V2 BS A → curl 重放 | `.../diagnostics/aphi_team7_av2_bs_curl_replay_helpers.h` |
| 接触邻居普查 | `.../diagnostics/aphi_team7_native_contact_census_helpers.h` |
| 自由绝缘 Neumann（P2） | `.../diagnostics/aphi_free_insulation_neumann_helpers.h` |
| 谐波平板（P3） | `.../diagnostics/aphi_slab_harmonic_helpers.h` |
| TEAM7 shapes | `.../diagnostics/aphi_team7_native_team7_shapes.h` |
| 导电总场 probe | `tests/.../test_3d_aphi_ck_team7_native_geometry_bz_reference_probe/` |
| P2 盒子 | `tests/.../test_3d_aphi_ck_const_a_insulator_phi/` |
| P3 求解 | `tests/.../test_3d_aphi_ck_slab_harmonic_solve_ay/` |

## 冻结 reload

- 快照：`reload_cases/multires_legacy_dp3_l2_fb08/`（fb=0.08）
- 发布 id：`multires_legacy_dp3_l2`

## 复现脚本（`next_round/`）

| 脚本 | 用途 |
| --- | --- |
| `run_R0_reproduce_fb08.sh` | 冻结最佳 |
| `run_R0T_tight.sh` | 容差对照 |
| `run_P1_source_refs.sh` / `run_all_R0_P1.sh` | 源场地板 |
| `run_P2_const_a_free_insulation.sh` | P2 盒子 |
| `run_R2_team7_free_insulation.sh` | R2（否决） |
| `run_P3_slab_harmonic_solve.sh` | P3 平板 |
| `run_R3_plate_refine_1p5.sh` | R3（失败） |
| `run_R3_plate1p5_diagnose.sh` | 接触诊断 |
| `run_R3b_plate_h_match.sh` | R3b（失败） |
