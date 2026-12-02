# TEAM7 对照数据（入 git）

**追踪**：`reference/` 实验参考 CSV，以及少量 FINDINGS markdown。  
**不追踪**：probe / comparison / four_l2 等计算结果（见仓库根 `.gitignore`）。本地仍可保留这些目录作对照，但勿 `git add`。

| 目录 | 内容 |
| --- | --- |
| `reference/` | 实验 Bz 参考（A1/A2，mT）与探针定义；与 `tests/.../reference_data/team7` 同源 |
| `C0b/*.md` | 真空 A_src 分裂诊断文字结论 |

过线复现请用冻结脚本（会现场求解，不依赖本目录历史探针）：

`tests/extra_source_and_tests/3d_examples/test_3d_aphi_ck_team7_native_geometry_bz_reference_probe/run_frozen_fb08_four_l2_pass.sh`
