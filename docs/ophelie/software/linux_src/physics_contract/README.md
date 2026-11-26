# physics_contract（软件侧物理/case 契约）

本目录存放 **Ophelie 桌面客户端** 对物理求解器的约定：CLI、case 字段、日志关键字。

## 隔离规则（强制）

1. **软件功能改动只许落在** `docs/ophelie/software/linux_src/`（含本目录、`coldcrucible_solver/`、`desktop/`、`examples/`）。
2. **禁止**在本软件分支修改 `tests/extra_source_and_tests/**` 来实现产品行为。  
   物理算法（含 Doc245 沉降物理退出）由物理开发仓维护；合入后由本分支 **消费 binary + CLI**。
3. 临时联调可设环境变量指向物理机已编译 binary，无需在本分支重编物理源码：
   - `OPHELIE_BUILD=/path/to/SPHinXsys/build`
   - 或 `OPHELIE_BIN_NC_RUN=/path/to/.../test_3d_ophelie_french_natural_convection_frozen_q`
   - 快捷：`source linux_src/physics_contract/use_physics_build_env.sh`

## 文件

| 文件 | 用途 |
|------|------|
| `SETTLE_PHYSICS_EXIT.md` | 沉降物理退出：客户端适配说明 |
| `nc_run_cli.md` | `nc_run` 依赖的 CLI 清单 |
| `case_schema_settle.json` | `run.hydro_settle_*` 字段约定 |
| `use_physics_build_env.sh` | 联调时指向物理仓 Doc245 binary |
