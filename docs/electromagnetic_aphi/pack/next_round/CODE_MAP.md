# TEAM7 A–φ 源码入口（合并原 CODE_INVENTORY / SOURCE_MAP）

相对仓库根。过线 case：  
`tests/extra_source_and_tests/3d_examples/test_3d_aphi_ck_team7_native_geometry_bz_reference_probe/`

| 角色 | 路径 |
| --- | --- |
| 粒子生成 / MR / fine_band / dp_plate | `tests/.../particle_generation_em/particle_generation_em.cpp` |
| 几何 CLI / reload / h_match | `.../diagnostics/aphi_team7_native_geometry_config.h` |
| Contact 求解、焦耳、reload、分区 σ / reaction 相位 env | `.../diagnostics/aphi_team7_native_reload_geometry_helpers.h` |
| Bz 探针 / 符号冻结 | `.../diagnostics/aphi_team7_native_bz_reference_probe_helpers.h` |
| 线圈源 | `.../diagnostics/aphi_team7_native_coil_source_helpers.h` |
| 自由绝缘 Neumann | `.../diagnostics/aphi_free_insulation_neumann_helpers.h` |
| 谐波平板 | `.../diagnostics/aphi_slab_harmonic_helpers.h` / `aphi_slab_air_*` |
| 矩阵自由 reaction（含相位） | `.../aphi_matrix_free_operator_ck.*`、`aphi_reaction_ck.*` |
| 四项 L₂ 门控脚本 | `docs/.../next_round/scripts/report_four_l2.py` |
| 实验参考 CSV | `baselines/reference/` 与 `tests/.../reference_data/team7/` |

## 冻结 reload

- 快照：`reload_cases/multires_legacy_dp3_l2_fb08/`
- 运行别名：`multires_legacy_dp3_l2`
