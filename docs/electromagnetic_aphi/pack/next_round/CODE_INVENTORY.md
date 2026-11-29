# 本轮代码清单（相对仓库根）

基线：`e148e2492`。交接总览见 `HANDOFF_4090_2026-11-29.md`。

## 修改（已有文件）

| 路径 | 要点 |
| --- | --- |
| `tests/.../particle_generation_em/particle_generation_em.cpp` | `--team7-dp-plate`；板 h match；MR |
| `.../diagnostics/aphi_team7_native_geometry_config.h` | `dp_plate`、`TEAM7_PLATE_H_MATCH_AIR` |
| `.../diagnostics/aphi_team7_native_reload_geometry_helpers.h` | 板 adaptation；**GMRES apply/Jacobi options 按值捕获**；h_match |
| `.../diagnostics/aphi_team7_native_bz_reference_probe_helpers.h` | census / Jn / AV2 hook |
| `.../diagnostics/aphi_team7_native_coil_source_helpers.h` | 线圈源导出 |
| `.../diagnostics/aphi_team7_native_mr_probe_helpers.h` | MR 探针 |
| `.../diagnostics/aphi_team7_native_team7_shapes.h` | shapes / 板 |

## 新增 helpers

| 路径 | 用途 |
| --- | --- |
| `aphi_free_insulation_neumann_helpers.h` | P2 自由绝缘 |
| `aphi_slab_harmonic_helpers.h` | P3 谐波平板 |
| `aphi_team7_native_contact_census_helpers.h` | R3 接触普查 |
| `aphi_team7_av2_bs_curl_replay_helpers.h` | A-V2 BS A→curl；BS 核 |
| `aphi_team7_source_induction_split_c0_helpers.h` | C0/C0b 真空 A_src 分裂 |
| `aphi_team7_source_induction_split_c1_helpers.h` | C1 BS A_src 分裂 |

## 新增测试

| 路径 | 用途 |
| --- | --- |
| `test_3d_aphi_ck_const_a_insulator_phi/` | P2 |
| `test_3d_aphi_ck_slab_harmonic_inject_ay/` | P3 注入 |
| `test_3d_aphi_ck_slab_harmonic_solve_ay/` | P3 求解 |
| `test_3d_aphi_ck_team7_native_source_induction_c0/` | C0/C1（`TEAM7_C1_BS_ASRC=1`→C1） |

## 关键 / 常用环境变量

| 变量 | 说明 |
| --- | --- |
| `TEAM7_PHI_FREE_INSULATION` | TEAM7 直挂自由绝缘（否决，保持 0） |
| `TEAM7_PLATE_H_MATCH_AIR` | 板 h 对齐（R3b，未挽救） |
| `TEAM7_AV2_CURL_REPLAY` | 真空 A-V2 |
| `TEAM7_C1_BS_ASRC` | 1=C1 BS 源场分裂 |
| `TEAM7_C1_BS_NEAR_ONLY` / `MARGIN_M` / `THREADS` | C1 填充范围与线程 |
| `TEAM7_GMRES_TOL` / `MAX_OUTER` / `DIAGNOSTIC_MAX_TRUE_REL` | GMRES |

## 包内

`pack/next_round/run_*.sh`、`scripts/`、本清单与 `HANDOFF_*.md` 入 git。  
`logs/`、`reports/`、`archives/`、大 CSV、`pack/code` 副本等 **忽略**。
