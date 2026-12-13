# OPHELIE Windows 系统软件工作总结

日期：2026-11-23  
工作分支：`ophelie-windows`  
基线提交：`832dbc782`（交接包记录的 OPHELIE 集成 SHA；本机后续大量桌面/求解器改动在工作树推进）  
目标产品名：《冷坩埚数值模拟统一计算软件》  
交付形态（本轮终点）：Windows x64 **免安装 ZIP 试用包**

本文把本轮在 **Windows 本机**上做软件（桌面 UI + SYCL CPU 求解器 + 两案交付路径 + 打包）的过程、工具、做法、踩坑与处理方式集中写清，便于对内复盘，也可作为给甲方/协作方的背景说明。

---

## 1. 我们要做成什么

### 1.1 产品目标

在 Windows 上交付一套可试用的冷坩埚桌面软件，要求：

1. **一个主窗口**切换「自然对流」与「机械搅拌」两案；
2. 调用本机编译好的 **SYCL CPU** 求解器（不依赖独立 NVIDIA GPU 做求解）；
3. 覆盖甲方关心的主线能力：装配/几何、参数、生成粒子、开算/停算、时间步与日志、结果回放；
4. 加热交付口径以 **电磁（EM）冻结空间焦耳热** 为主，均匀体积热与等温作为对照菜单项保留；
5. 最终打出 **解压即用的 zip**，方便先发给甲方试用、再按反馈优化。

### 1.2 与 Linux 路线的关系

| 平台 | 求解设备 | 角色 |
|---|---|---|
| Linux（软件机 / 3090 Ti 等） | SYCL GPU（CUDA 后端） | 物理与长算回归、框架 EM 参考 |
| Windows（本工作） | SYCL CPU（优先 `opencl:cpu`） | 甲方常用办公/工程机环境、桌面产品与打包 |

两边共用同一套 OPHELIE 求解器源码与 case/CLI 契约；Windows 侧重点是 **可运行的桌面产品闭环**，而不是把 Linux GPU 路径原样搬过去。

### 1.3 两案交付口径（最终）

| 工况 | 粒子准备 | 求解主路径 | 说明 |
|---|---|---|---|
| 自然对流（NC） | `test_3d_ophelie_client_nc_glass_relax` | `test_3d_ophelie_french_natural_convection_frozen_q` + `--client-nc-geometry` / `--client-nc-material` + EM 冻结 Q | 一次 EM → 冻结空间 Q → 热扩散 + 流动 |
| 机械搅拌 | `test_3d_ophelie_client_stirring_glass_relax`（`--bodies=all`） | F0 等温弹性 FSI；F1 加热弹性 FSI（默认 EM 冻结 Q） | F1 另保留均匀体积热 / 等温对照 |

---

## 2. 环境、工具与目录约定

### 2.1 硬件与系统（本机实测）

- OS：Windows 10/11 x64（开发机记录含 `win32 10.0.26300`）
- CPU 示例：`Intel Core Ultra 9 285H`（`sycl-ls` / 运行摘要中 `is_cpu=1`）
- 用途：编译 + GUI + CPU 短跑验收；不作为 GPU 求解验收机

### 2.2 工具链

| 类别 | 工具 | 用途 |
|---|---|---|
| IDE / Agent | Cursor（Composer / Agent） | 读代码、改桌面与求解器、写脚本、排障、打包 |
| C++ 编译 | Visual Studio 2022 Community（`vcvars64`） | MSVC 运行库、链接环境 |
| SYCL / CPU 后端 | Intel oneAPI DPC++（`icx`，本机曾用 2025.3） | 求解器 SYCL；运行时 `libmmd.dll`、`sycl8.dll`、`ur_*`、OpenCL 适配 |
| 构建 | CMake + Ninja | 求解器 `D:\sxbuild`；桌面 `D:\sxbuild-desktop` |
| GUI | Qt 6（vcpkg `x64-windows`） | Widgets 主窗口 |
| 三维 | VTK 9.x（vcpkg，`vtk[qt]`） | STL / VTP 视窗 |
| 包管理 | vcpkg（`D:\VCPKG\vcpkg`） | Qt、VTK、SimTK、TBB、fmt、Boost 等 |
| 进程 / 脚本 | PowerShell、cmd、`taskkill` | 启停 GUI、编译、打包、杀残留求解进程 |
| 依赖排查 | `dumpbin /DEPENDENTS` | 列 exe/dll 依赖，指导 zip 随包 DLL |
| 结果查看（可选） | ParaView | 后处理一键打开；未装时仍可用内置 VTK |

### 2.3 关键目录

| 路径 | 含义 |
|---|---|
| `D:\SPHinXsys-Github\SPHinXsys-source` | 源码仓库 |
| `D:\sxbuild` | 求解器 Release 构建树（`OPHELIE_BUILD_ROOT` 开发默认） |
| `D:\sxbuild-desktop` | 桌面程序构建目录 |
| `software/desktop/` | Qt+VTK 桌面源码、`run_desktop.bat`、`pack_windows_zip.ps1` |
| `software/examples/` | `natural-convection` / `mechanical-stirring` 的 `case.json` |
| `D:\ophelie-dist\` | 试用包 stage 与 zip 输出 |

### 2.4 日常启动方式（开发机）

**不要**裸双击 `D:\sxbuild-desktop\ophelie_desktop_qt.exe`。  
正确方式：

```bat
D:\SPHinXsys-Github\SPHinXsys-source\software\desktop\run_desktop.bat
```

该脚本会注入：

- oneAPI `compiler\...\bin`（否则缺 `libmmd.dll`）
- vcpkg `bin` 与 `QT_PLUGIN_PATH`（避免 VisIt/其它 Qt 抢 PATH）
- `OPHELIE_BUILD_ROOT=D:\sxbuild`
- `SPHINXSYS_SYCL_DEVICE=cpu`

---

## 3. 我们都干了什么（按工作线）

### 3.1 Windows SYCL CPU 求解基线（W0–W1）

1. 固定分支与 SHA，确认 oneAPI + VS 环境可 `sycl-ls`（含 `opencl:cpu`）。
2. 分构建目录编译 OPHELIE 相关目标，避免和 GUI 工具链搅在一起。
3. 先跑通最小 SYCL / 小算例，再接甲方几何两案 CLI：
   - NC glass relax → NC frozen_q 短窗
   - 搅拌 glass relax（`bodies=all`）→ F0 弹性 FSI 短窗
4. 记录设备名、粒子数、物理时间、`summary.json` / 日志，作为 GUI 同参对照证据。

### 3.2 桌面程序骨架与产品 UI（W2 + 示意布局）

在 `software/desktop` 落地 Qt6 Widgets + VTK 主程序 `ophelie_desktop_qt`，逐步对齐「冷坩埚仿真」示意：

| 模块 | 内容 |
|---|---|
| 工况选择 | 下拉加载 `examples/*/case.json` |
| 前处理 | 装配角色树（中文名/颜色/显隐）、导入 STL、材料与几何参数、生成粒子 |
| 计算 | 设备选择、开始/停止、共用 VTK 视窗、时间步 / 监控 / 日志页签 |
| 后处理 | 结果序列与帧滑条、加载 VTP、结果目录、可选 ParaView |
| 运行控制 | `QProcess` 异步调求解器；忙态禁用参数与开算；停止杀进程树 |

配套能力陆续补齐：

- 参数面板：功率、时长、转速、加热模式、材料（σ、μ）、桨 E/ρ/ν、坩埚内径、桨最低点高度等；
- 参数化坩埚预览（中心 / +Z 固定的半透明圆柱）；
- 桨高度改动 → 视窗即时预览 + relax `--paddle-z-min`；
- 剖切平面、装配层显隐；
- 应用图标资源；
- VTP 按场着色 / 色标重标定（含桨 `VonMisesStress`）；
- 运行结束写 `result-index.json`，并追加 `events.ndjson`（started / progress / finished|cancelled|failed）。

### 3.3 求解器与 GUI 的契约

桌面不内嵌 SPH，而是：

1. 读 `case.json` 得到 `relax_exe_rel` / `run_exe_rel` / `run_exe_heated_rel` 与默认参数；
2. 用 `OPHELIE_BUILD_ROOT`（或安装包的 `runtime/`）拼出绝对路径；
3. `SolverProcess` 以独立工作目录启动 exe，抓 stdout/stderr 按行进日志；
4. 从日志解析进度；从 output / `windows_runs/...` 找 VTP 与 monitor CSV。

示例预设：

- [`software/examples/natural-convection/case.json`](../../software/examples/natural-convection/case.json)
- [`software/examples/mechanical-stirring/case.json`](../../software/examples/mechanical-stirring/case.json)

### 3.4 加热交付：从「开发短跑」抬到「EM 主路径」

早期 GUI 为了先打通，NC/F0 多用等温或均匀热短跑。甲方验收口径明确后，做了这些切换：

1. **NC**：默认改为 EM 冻结焦耳热  
   - `--spatial-frozen-q`、`--target-power`、`--em-control=fixed-power`、`--enable-thermal-diffusion`  
   - 等温 `--zero-q` 仅作对照。
2. **搅拌 F1**：从「规定体积热」升级为可走 **EM Phase A → CIC 沉积空间 Q → 采样**，CLI 形如 `--heat-mode=em-frozen-q|uniform`；  
   框架参考来自 `french_stirring_em`，但几何仍用甲方 client STL / reload。
3. **桌面加热下拉**：`电磁加热（EM 冻结Q）` / `均匀体积热` / `无热源（等温）`，按工况生成不同 argv。
4. **桨 Von Mises**：F0/F1 Rotor VTP 输出 `VonMisesStress`，界面可选该场着色。

### 3.5 时间步页按「终端口径」重做

用户反馈：时间步页不应只是 EM 阶段静态摘要，而要像终端一样滚动显示 `N`/`adv`、各类 `dt`，并按工况隐藏无关列（NC 无固体则不显示 `solid_sub`）。

已实现要点：

- 顶栏实时字段：`t`、`N|adv`、`dt`、`solid_sub`（仅搅拌）、`U_max`、`wall`；
- 黑底「最新一行」与终端同口径；
- 下表按步进追加；列集搅拌 / NC / relax 不同；
- **运行中**以 stdout 为准，禁止用旧 monitor CSV 回填造成「卡在别的算例」的错觉；
- EM Phase A / φ-PCG 只更新阶段提示，不伪装成物理步进样本。

### 3.6 进程生命周期与结果落盘

- 停止：`taskkill /PID <pid> /T /F`，避免子进程残留继续算；
- 结束态区分：用户取消 / 正常完成 / 失败（含数值门控 abort）；
- 输出目录：搅拌常用 `runtime/windows_runs/desktop_F0_smoke` 与 `desktop_F1_heat`；NC 多用求解器 cwd 下 `output/`。

### 3.7 免安装 ZIP 试用包（M6 首轮）

脚本：[`software/desktop/pack_windows_zip.ps1`](../../software/desktop/pack_windows_zip.ps1)

产出（本轮）：

- Stage：`D:\ophelie-dist\OPHELIE-Windows-CPU-2026-11-23\`
- Zip：`D:\ophelie-dist\OPHELIE-Windows-CPU-2026-11-23.zip`（约 **136 MB** 压缩 / stage 约 **415 MB**）

包内结构：

```text
OPHELIE-Windows-CPU-<date>/
  启动_OPHELIE.bat
  README_快速使用.md
  bin/          # 桌面 exe + Qt/VTK/oneAPI 等 DLL + Qt plugins
  examples/     # 两案 case.json（去掉硬编码 D:/sxbuild）
  runtime/      # 镜像 sxbuild 相对路径的求解器 exe + STL + windows_runs/
```

为支持安装树，还改了：

- `MainWindow`：`OPHELIE_EXAMPLES_ROOT` / `../examples` 等候选路径；
- `CaseProject`：环境变量 `OPHELIE_BUILD_ROOT` 优先于失效的绝对 `build_root_hint`；`dataDir` 优先 `buildRoot + data_dir_rel`。

本机冒烟：从 stage 启动 GUI 可驻留；包内 relax exe 可加载并响应 `--help`。

---

## 4. 怎么做的（工作方法）

### 4.1 总体节奏

```mermaid
flowchart LR
  baseline[固定SHA与工具链] --> cpuSolve[SYCL_CPU求解CLI]
  cpuSolve --> guiView[Qt_VTK视窗]
  guiView --> wireCli[GUI接线QProcess]
  wireCli --> heatEm[EM交付路径]
  heatEm --> uxPolish[时间步监控后处理]
  uxPolish --> zipPack[免安装ZIP]
  zipPack --> clientFb[甲方反馈再优化]
```

原则：

1. **先 CLI 证据，再 GUI 同参**——界面能开但求解没过，不算通；
2. **先短窗，再谈长算**——CPU 上 EM Phase A 可能数分钟，短窗用于接线与回归；
3. **交付默认与对照路径分离**——菜单保留均匀热/等温，但不把对照当交付默认；
4. **打包延后到主路径可用之后**——避免把半成品路径写死进安装树。

### 4.2 编译与重编习惯

开发机典型命令形态（需先 `setvars.bat` + `vcvars64.bat`）：

```bat
cmake --build D:\sxbuild --target <solver_target> -j 8
cmake --build D:\sxbuild-desktop -j 8
```

改 DLL/exe 前常先结束 `ophelie_desktop_qt` / 相关求解进程，避免文件锁导致链接失败。

### 4.3 联调手法

1. 看 GUI「日志」页是否出现与终端相同的 `[ophelie]...` 行；
2. 对照 `windows_runs/.../summary.json`、monitor CSV、VTP；
3. 对「卡住」先分清：真死锁 / 无打印的长阶段 / UI 解析错了旧文件；
4. 用 `dumpbin` 与 stage 启动验证打包依赖，而不是只在开发 PATH 下双击成功。

### 4.4 文档与交接材料

本轮相关说明还分布在：

- [`OPHELIE_WINDOWS_SYCL_CPU_CURSOR_START_GUIDE_2026-11-22.md`](OPHELIE_WINDOWS_SYCL_CPU_CURSOR_START_GUIDE_2026-11-22.md) — 开工与 W0–W3 清单  
- [`OPHELIE_WINDOWS_DESKTOP_UI_PROGRESS_2026-11-22.md`](OPHELIE_WINDOWS_DESKTOP_UI_PROGRESS_2026-11-22.md) — UI/短跑推进表（打包前）  
- 总任务书 / Linux 精简交接包 — 产品范围与参考实现来源  

本文是把「Windows 软件整条线」收成一份复盘。

---

## 5. 碰到的问题与解决办法

### 5.1 桌面启动：缺 `libmmd.dll` / Qt 插件错乱

**现象**：裸双击 exe 弹系统错误，或界面异常。  
**原因**：`icx` 链接依赖 oneAPI 运行库；VTK 的 Qt 必须与 vcpkg Qt 一致，PATH 上其它 Qt（如 VisIt）会抢插件。  
**处理**：统一用 `run_desktop.bat` / 安装包 `启动_OPHELIE.bat` 注入 `PATH`、`QT_PLUGIN_PATH`。

### 5.2 NC 加热功率被材料预设清掉

**现象**：GUI/CLI 设了 `--target-power=30000`，实际仍漂到其它功率（如 50 kW 口径）。  
**原因**：`--client-nc-material` 与 `syncFrenchReducedToParameters` 会覆盖 CLI 目标功率。  
**处理**：修正同步逻辑，使固定功率控制与标定链（`P_raw` → 电流 → `P_joule`）尊重用户/`--target-power`；短跑证据见 `desktop_NC_heat`（`smoke_passed=1`）。

### 5.3 时间步页「卡住」或显示错算例

**现象**：终端已在刷 F1/EM 日志，UI 时间步仍像旧 NC/F0 或只有几个阶段名。  
**原因组合**：

1. 运行中仍用旧 monitor CSV 镜像填表；
2. F1 `adv=` 行用 `'\n'` 未 `endl`，经 `QProcess` 管道缓冲，GUI 长时间看不到进度；
3. 早期把 EM 阶段行当成「进度表」主体，不符合用户要的终端式 `N/dt`。

**处理**：

- 运行中禁用 CSV 回填；
- F0/F1 进度改 `std::endl` 强制刷新；
- 时间步页改为实时字段 + 按 adv/N 追加；EM 阶段只进状态行。

### 5.4 搅拌 relax「像死机」、尤其只选 rotor/wall

**现象**：生成粒子很久无输出，或局部 body 组合更慢。  
**原因**：LevelSet / 精化与 `dp`、选中 body 集合强相关；部分路径日志不够密。  
**处理**：加强 relax 进度输出；理清 domain 与 Reload 合并；GUI 提示长阶段；开发短跑用更大 `dp`、更少 `relax-steps`。Rotor-only 等组合仍可能慢，属物理/离散代价，不是 GUI 假死唯一解释。

### 5.5 F1 EM 接入时的粒子/类型问题

**现象**：移植 Von Mises / EM 相关代码时出现 `DynamicCast` 空指针等。  
**处理**：对桨粒子取址改为 `&rotor.getBaseParticles()` 等正确入口；保证 VTP 场与 UI 色标名一致（`VonMisesStress`）。

### 5.6 Linux NC 命令「卡住」（协作对照）

**现象**：长命令长时间无新输出，被误认为 hang。  
**原因**：`--hydro-settle-time=1.0` 等静水沉降阶段中间打印少。  
**处理**：按阶段预期等待；与 Windows UI「无打印 ≠ 未运行」同一类认知问题。

### 5.7 物理口径澄清（避免做错交付）

与用户对齐后的理解：

| 话题 | 结论（交付语境） |
|---|---|
| 浮力 / Boussinesq | 主要在 NC 加热路径 |
| μ(T) | 主要在 NC |
| 热应变 | 概念上对桨固体；F1 当前关闭/不作为主验收 |
| NC 均匀体积热 | 可忽略，非甲方主需 |
| 均匀热菜单 | 搅拌对照功能，保留下拉，不当默认 |

### 5.8 打包路径写死 `D:/sxbuild`

**现象**：开发机 case.json 带 `build_root_hint: D:/sxbuild`，拷到甲方机必然找不到 exe。  
**处理**：打包时去掉 hint；启动脚本设 `OPHELIE_BUILD_ROOT=<包>/runtime`；`CaseProject` 让环境变量覆盖失效绝对路径；examples 用 `OPHELIE_EXAMPLES_ROOT`。

### 5.9 运行库体积与干净机风险

**现象**：Qt/VTK/SYCL/OpenBLAS/SimTK 依赖链长。  
**处理**：zip 采用「尽量自带 DLL + 说明 VC++ 红距」策略；用 `dumpbin` 闭包拷贝 + 显式 oneAPI OpenCL 适配器（`ur_adapter_opencl.dll` 等）。干净机全量验收仍留给甲方反馈后补测。

### 5.10 停止计算后进程仍在

**现象**：只杀父进程时子求解器可能残留。  
**处理**：`SolverProcess::stop` 走 `taskkill /T`，并在 finished 回调里区分「用户取消」。

---

## 6. 关键代码与产物清单

### 6.1 桌面（节选）

| 路径 | 作用 |
|---|---|
| `software/desktop/src/MainWindow.cpp` | 主流程、日志解析、时间步表、结果索引 |
| `software/desktop/src/CaseProject.cpp` | case.json / 构建根 / 数据目录解析 |
| `software/desktop/src/ParamPanel.*` | 参数与 CLI 参数拼装、加热模式 |
| `software/desktop/src/VtkViewWidget.*` | STL/VTP、剖切、场着色、Von Mises |
| `software/desktop/src/SolverProcess.*` | QProcess、停止进程树 |
| `software/desktop/src/MonitorPlotWidget.*` | 监控曲线 |
| `software/desktop/run_desktop.bat` | 开发机启动 |
| `software/desktop/pack_windows_zip.ps1` | 试用包打包 |

### 6.2 求解器目标（节选）

| 目标 | 角色 |
|---|---|
| `test_3d_ophelie_client_nc_glass_relax` | NC 粒子 |
| `test_3d_ophelie_french_natural_convection_frozen_q` | NC 求解（含 EM 冻结 Q） |
| `test_3d_ophelie_client_stirring_glass_relax` | 搅拌粒子 |
| `test_3d_ophelie_client_stirring_f0_elastic_fsi` | 搅拌等温弹性 FSI |
| `test_3d_ophelie_client_stirring_f1_heated_elastic` | 搅拌加热弹性 FSI（EM/均匀） |

### 6.3 已留下的短跑证据目录（开发机）

| 目录 | 含义 |
|---|---|
| `D:\sxbuild\windows_runs\desktop_nc_smoke_2026-11-22\` | NC 等温/冒烟 |
| `D:\sxbuild\windows_runs\desktop_NC_heat\` | NC EM 加热短跑 PASS |
| `D:\sxbuild\windows_runs\desktop_F0_smoke_2026-11-22\` | F0 弹性短窗 PASS |
| `D:\sxbuild\windows_runs\desktop_F1_heat\` | F1 加热路径（含后续 EM 接线验证） |

### 6.4 发给甲方的包

| 项 | 值 |
|---|---|
| 文件 | `D:\ophelie-dist\OPHELIE-Windows-CPU-2026-11-23.zip` |
| 入口 | 解压后 `启动_OPHELIE.bat` |
| 说明 | 包内 `README_快速使用.md` |
| 前置 | 多数机器已有；若缺 CRT 则装 VC++ 2015–2022 x64 运行库 |

---

## 7. 验收对照（Windows 软件视角）

| 项 | 状态（本轮） |
|---|---|
| Windows CPU 环境可编译可跑 | 通过 |
| 三维界面 STL/VTP | 通过 |
| NC 端到端短跑（含 EM 加热路径） | 通过（短窗证据） |
| 搅拌 F0 新算短窗 | 通过 |
| 搅拌 F1 + EM 冻结 Q | 已接线并短验证；CPU 上 Phase A 耗时需向甲方说明 |
| 停止无残留 / 取消可辨 | 代码已接 |
| 时间步终端式展示 | 已按工况分列实现 |
| 免安装试用包 | 已产出 zip，本机 stage 冒烟通过 |
| 干净办公机全量验收 | **未做完**（依赖甲方反馈环境） |
| Setup.exe 正式安装程序 | **未做**（明确延后） |

---

## 8. 已知限制（写给自己和甲方）

1. 仅 Windows x64 + Intel SYCL **CPU**；不是 Linux GPU 同性能体验。  
2. EM Phase A（φ-PCG）在 CPU 上可能数分钟几乎无物理时间推进，属预期。  
3. 包内默认是开发/验收 **短跑参数**，不代表生产长时程。  
4. ParaView 为可选外置软件。  
5. 界面与性能将按甲方反馈迭代；本 zip 是 **试用反馈包**，不是最终冻结版。

---

## 9. 建议的后续（等甲方反馈后再做）

1. 在未装 VS/oneAPI 的干净 Windows 上重装 zip，记录缺 DLL / OpenCL CPU 运行时问题并补进包或 README。  
2. 按反馈改时间步/监控文案、默认短跑时长、EM 阶段进度条。  
3. 若需要正式感，再做 Inno/NSIS Setup.exe（开始菜单、卸载）。  
4. 补齐人工截图与一页「甲方操作录屏脚本」。  
5. 将已验证的 Windows 专用提交合回 OPHELIE 集成分支，并在 Linux GPU 上回归 CLI，防止双平台漂移。

---

## 10. 一句话收束

本轮在 Windows 上把 OPHELIE 从「能编译的求解器 + 示意 UI」推进到了：**可切换两案的 Qt/VTK 桌面产品、CPU 上的 EM 交付加热路径、终端口径的时间步监控，以及一份可发给甲方的免安装 ZIP 试用包**；过程中主要矛盾集中在运行库 PATH、日志刷新与 UI 解析、NC 功率同步、以及安装树路径去硬编码——这些问题都已在本机闭环里对症处理，剩余风险主要在干净客户机环境与长算体验，适合用甲方反馈驱动下一轮优化。
