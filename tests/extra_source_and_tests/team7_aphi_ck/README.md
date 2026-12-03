# TEAM7 A-phi CK（独立移植包）

从 `~/sphinxsys` 迁入的 **TEAM7 native Bz reference probe** 冻结过线 case，以及它所依赖的 `electromagnetic_dynamics` A-phi CK 框架。

## 隔离约定

| 路径 | 用途 |
|------|------|
| `extra_src_shared/electromagnetic_dynamics/` | 仅供本包 Team7 目标链接（`team7_aphi_ck_electromagnetics`） |
| `3d_examples/test_3d_aphi_ck_team7_native_geometry_bz_reference_probe/` | 冻结四项 L₂≤10% 探针算例 |
| `3d_examples/particle_generation_em/` | TEAM7 播粒 / reload 生成（目标名 `particle_generation_em_team7_aphi`，避免与仓库已有 `particle_generation_em` 冲突） |
| `3d_examples/reference_data/team7/` | muFEM 参考 CSV |
| `frozen_assets/reload_cases/multires_legacy_dp3_l2_fb08/` | 冻结 reload（**不入库**，见 `LOCAL_ONLY_LARGE_FILES.txt`） |
| `scripts/report_four_l2.py` | 四项 L₂ 门控报告 |

**不**进入 `extra_src/shared/electromagnetic_ophelie/`，**不**并入通用 `extra_sources_3d`。仓库内其它 Ophelie / Biot–Savart case 不链接本包电磁代码。

CMake 开关：`SPHINXSYS_BUILD_TEAM7_APHI_CK`（默认 ON）。

## EM-Biot 核心 API 适配（相对 `~/sphinxsys`）

本包内已做最小源码适配，**仅改 Team7 独立树**，不动 Ophelie：

| `~/sphinxsys` | EM-Biot |
|---|---|
| `defineMaterial<...>()` | `defineMatterMaterial<...>()` |
| `defineBodyLevelSetShape(...)->...`（返回指针） | `.` 链式（返回引用） |
| `generateParticles<...>()` 赋给 `T*` | 赋给 `T&`，成员用 `.` |
| `IOEnvironment(sph_system)` | `IO::initEnvironment()` / `IO::getEnvironment()` |

## 冻结配置（勿改）

见 `3d_examples/test_3d_aphi_ck_team7_native_geometry_bz_reference_probe/FROZEN_FB08_FOUR_L2_PASS.md`。

期望：A1–B1 / A2–B2 × 0°/90° 相对 L₂ 均 ≤10%（复验 max≈0.0976）。

## 构建与复现

见同目录 `run_frozen_fb08_four_l2_pass.sh`。
