# OPHELIE Linux 预览包 — 交付清单与版本说明

## 1. 交付物

| 文件 | 说明 |
|---|---|
| `ophelie-linux-0.2.0-client-preview-16d67c9d0.tar.gz` | 解压即用主包（约 80 MB） |
| 同名 `.sha256` | 完整性校验 |
| 本 `client_reports/` 目录 | 使用大纲、测试报告、范围说明等 |

**路径（开发仓）**：`docs/ophelie/software/linux_src/dist/`

**SHA256**：`1e83fedbd1ee29506fd1d1fc66546828aaccb69443f4f85398fe68750a96d86e`

**VERSION.txt 摘要**

- product: OPHELIE Cold Crucible Desktop (Linux)  
- bundle_version: `0.2.0-client-preview`  
- git_sha: `16d67c9d0`  
- password_policy: never bundled  

## 2. 包内主要目录

| 路径 | 内容 |
|---|---|
| `启动OPHELIE.sh` | 推荐入口 |
| `bin/` | 桌面启动脚本、`env.sh`、`coldcrucible-solver` 等 |
| `lib/` | Qt/VTK/SYCL 等运行库 |
| `solver/` | 原生求解/预处理相关二进制 |
| `examples/natural-convection/` | 自然对流示例与资产 |
| `examples/mechanical-stirring/` | 机械搅拌示例与资产 |
| `docs/QUICKSTART_zh.txt` | 一页纸快速说明 |

## 3. 目标机检查清单（发给甲方可勾选）

- [ ] Ubuntu 类系统 + 图形桌面  
- [ ] 已安装 NVIDIA 驱动（若要用 GPU）  
- [ ] `sha256sum -c` 校验通过  
- [ ] `./启动OPHELIE.sh` 能出主窗口  
- [ ] 能打开自然对流示例并看到装配  
- [ ] 能打开机械搅拌示例并看到装配  
- [ ] （可选）完成一次短时「检查→生成粒子→开始」  

## 4. 相关内部文档（不默认外发）

- 物理/case 变更：`../OPHELIE_PHYSICS_SOLVER_CASE_CHANGELOG_2026-11-24.md`  
- Windows 对齐：`../OPHELIE_LINUX_TO_WINDOWS_PARITY_HANDOFF_2026-11-24.md`  
- 求解器补丁：`../handoff_patches/2026-11-24_nc_thermal_bc_cli.patch`  
