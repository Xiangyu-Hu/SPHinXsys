# OPHELIE Windows 原生桌面软件开工说明

日期 2026-11-22  
执行对象：在 Windows 本机工作的 Cursor  
软件目标：一套 Windows 桌面应用，调用本机编译的自然对流和机械搅拌 SYCL CPU 求解器。

## 1. 开工材料

| 材料 | 用法 |
|---|---|
| 物理开发机最后一次上传的 OPHELIE 分支及已交接的 Git SHA | Windows 的求解器源码基线。交接包记录分支 `feature/EM-Biot-Savart`，Linux 软件机当时的基线是 `832dbc782`。Windows 以物理机交接时确认的提交为准，记录完整 SHA |
| 甲方两案交接资料、STL、配置及物性 | 按物理交接清单定位源文件。使用原始工况资料和各自的装配。保留单位、坐标变换和来源 |
| 软件开发总任务书 | 参考项目结构、界面功能和双平台验收要求 |
| `ophelie-software-discuss-slim-20261121_163636.tar.gz` | 参考 3090 Ti 软件工作区中的 `software/` 源码、Qt/VTK 实现、CLI 和结果契约。该工作区打包时的 `software/` 尚未纳入 Git |
| 可选的真实结果回放样本 | 若要先验证界面回放，从 Linux 或物理机复制一组 NC 和 F0 的真实 VTP、结果索引及时间信息。精简包只包含源码和 JSON 证据，实际 STL、Reload 和 VTP 需要从获准的项目目录另取 |

Windows 本机编译两案的 `.exe` 并生成所需粒子。可从 Linux 软件包选择性复用桌面代码。Windows 开工以物理提交就绪为准，独立于 Linux 软件改动的合并进度。阶段结论注明「Windows CPU 新算」或「历史回放」。

文件：[软件开发总任务书](https://chatgpt.com/library?file_id=libfile_9d8f3991c3c481919d89cf1a0c593be6&account_id=personal) · [3090 Ti 精简交接包](https://chatgpt.com/library?file_id=libfile_4fff34e55c3881918d4f602b392097e7&account_id=personal)

## 2. W0 固定基线与检查环境

1. 在 Windows 的 Cursor 本地窗口打开 OPHELIE 仓库。记录 `git status --short`、`git branch --show-current` 和 `git rev-parse HEAD`。按交接记录核对远程分支与所需提交。已有本地改动先保留。确认 SHA 后，从该提交另建 Windows 软件工作分支，例如 `ophelie-windows`。如需集成，将已验证提交合回 OPHELIE 分支。
2. 从 `docs/ophelie/reference/client_software_handoff_2026-11-21/` 核对实际资料结构，自查自然对流、搅拌预设、源码和 STL 是否齐备。交接脚本的 Linux 路径和 Bash 命令用于了解参数和工况。
3. 使用已初始化 Visual Studio C++ x64 和 oneAPI 的开发终端。记录 Windows 版本、CPU 型号、oneAPI 编译器版本、CMake、Ninja 以及项目实际用到的依赖。求解器与 GUI 分设构建目录。GUI 的 Qt、VTK 和其他 C++ 库使用彼此兼容的工具链、体系结构和运行库配置。

在已初始化上述环境的 PowerShell 中检查：

```powershell
Get-CimInstance Win32_Processor | Select-Object Name
Get-Command icx,icx-cl,sycl-ls,cmake,ninja -ErrorAction SilentlyContinue
cmake --version
sycl-ls
$env:ONEAPI_DEVICE_SELECTOR = 'opencl:cpu'
sycl-ls
```

`opencl:cpu` 是本计划优先验证的 SYCL CPU 路径。它筛选已安装的运行时所提供的设备。若改用其他经实机验证的 SYCL CPU 后端，记录其选择方式和依赖。若列不出 CPU，先区分终端初始化、运行时缺失和当前 CPU/Windows 组合的兼容性。Windows 求解只验收 CPU 路径，之前的 Windows GPU 问题可另行排查。GUI 工作可同时继续。

参考：[Intel 设备选择](https://www.intel.com/content/www/us/en/docs/oneapi/programming-guide/2025-1/device-selection.html) · [Intel Windows 编译驱动](https://www.intel.com/content/www/us/en/docs/oneapi/programming-guide/2025-0/invoke-the-compiler.html)

## 3. W1 验证 Windows SYCL CPU 求解

1. 先做最小 SYCL kernel。显式选 CPU，打印实际 device type、device name、backend，提交一次 kernel 并检查输出值。通过后，编译并运行本分支一个较小的真实 SPHinXsys SYCL 回归目标，确认能完成非零物理时间推进并产出结果。
2. 在当前源码查明 SYCL CMake 入口、执行策略、queue 创建和 GPU 目标参数。以 Windows DPC++ 构建新目录，确认编译与链接均启用 SYCL，设备代码可由已选 CPU 后端执行。平台层隔离 NVIDIA 专属设备目标（如 `nvptx64-nvidia-cuda`）和直接 CUDA 链接项。若源码硬编码 GPU 选择器，在执行层加入显式 CPU 选择，物理与通用 kernel 优先复用。记录实际 CMake 命令、目标名、生成的 `.exe` 路径及真实后端。找准仓库的 CMake 选项后，再固化成 Windows preset 或脚本。
3. 若最小 kernel 通过而 SPHinXsys 失败，保留第一个有用的编译错误或运行异常。分别检查编译目标和依赖、设备选择、USM 能力、精度、固定工作组或子组参数。每次只修已确认的问题。设备不可用时显示明确错误，成功状态以实际求解进程和输出为准。

### W1.1 建立本机两案 CLI 基线

| 顺序 | 交接包里的目标起点 | 首轮检查 |
|---|---|---|
| 自然对流粒子准备 | `test_3d_ophelie_client_nc_glass_relax` | 用本机程序读取甲方 NC STL，生成有独立记录的 Reload，核查粒子数量和范围 |
| 自然对流等温静水 | `test_3d_ophelie_french_natural_convection_frozen_q`，核实 `--client-nc-geometry`、`--client-nc-material` 等现行选项 | 优先复用交接的等温开发预设。在实际 SYCL CPU 上推进，记录摘要、真实时间和至少一帧新 VTP |
| 搅拌粒子准备 | `test_3d_ophelie_client_stirring_glass_relax`，核实 `--bodies=all` | 生成熔体、壁面及弹性桨所需数据，保留指纹、坐标及单位检查 |
| 搅拌 F0 短窗 | `test_3d_ophelie_client_stirring_f0_elastic_fsi` | 使用 `elastic_driven`，保持交接工况的参数口径。用短窗验证真实计算、弹性桨和结果输出。若钢件亚步慢，可依现有参数缩短开发时间窗并记录实际推进、相位和退出状态 |

按照物理提交的源码与说明核实所有目标和参数。开发数据应保留 NC 冻结黏度及借用电导率等口径，不能据此承诺正式物性验证。F0 未实际完成时，可先用物理机真实 F0 帧做 GUI 回放。F0 短窗和整圈验证分别记录。F1 的规定体积热属于开发路径，30 kW 为电源输入，真实 EM 热源和熔体吸收功率另行验收。

## 4. W2 先验证视窗，再接求解器

在 Windows 本地图形会话启动 Qt/VTK。首轮优先沿用参考包 Qt5 + VTK 的实现，核对 VTK 的 Qt 主版本及 `GUISupportQt`。确认能加载至少一个 STL 和一个真实 VTP，并能够旋转、缩放和切换显示。OpenGL 上下文属于三维显示依赖，与 SYCL CPU 求解独立检查。若界面打开但视窗黑屏，留存 OpenGL 初始化日志、renderer 和实际图形驱动信息，并检查 Qt 创建的上下文与 VTK 是否匹配。

### Windows 桌面程序启动（本机已实测）

不要只双击 `D:\sxbuild-desktop\ophelie_desktop_qt.exe`。该程序用 Intel `icx` 链接，缺 `libmmd.dll` 时会弹系统错误；且须使用 vcpkg 的 Qt 插件路径，避免 VisIt/其他 Qt 抢 PATH。

```bat
D:\SPHinXsys-Github\SPHinXsys-source\docs\ophelie\software\windows\desktop\run_desktop.bat
```

脚本会注入：`oneAPI compiler\...\bin`（`libmmd.dll`）、`D:\VCPKG\vcpkg\installed\x64-windows\bin`、`QT_PLUGIN_PATH`、`OPHELIE_BUILD_ROOT=D:\sxbuild`、`SPHINXSYS_SYCL_DEVICE=cpu`。

| 参考代码 | Windows 实施 |
|---|---|
| `software/desktop/src/MainWindow.cpp` | 将 `/home/ubuntu/...` 回退路径换成项目或安装目录相对路径。保留可显式指定的配置位置 |
| `software/bin/coldcrucible-solver` | 参考其调用方式。开发版可用 `QProcess` 将 Python 解释器作为程序，将 `-m coldcrucible_solver` 和 CLI 参数作为独立项传递，并设置可解析模块的工作目录或环境 |
| `software/coldcrucible_solver/paths.py` | 用可配置的 Windows 构建目录、明确的程序路径和实际 `.exe` 文件名。构建树与安装树均验证 |
| `cli.py`、`run.py` 和示例 `case.json` | 将 Windows 平台的 CPU 配置与原有 Linux GPU 配置分开。检查子进程环境、`gpu_required`、启动事件中的 `cuda:gpu` 和示例默认值。结果索引记录实际设备与后端，配置宣称或设备枚举仅作诊断 |
| `SolverProcess.cpp`、`run.py` | 保持事件流和退出码处理。将 Bash 和 POSIX 会话控制隔离到 Linux。Windows 试测取消、关闭窗口、失败退出和子进程回收，确保取消后无残留求解器。按实际行为说明能否保留已落盘帧 |
| `VtkViewWidget.cpp`、结果索引 | 使用真实结果文件测试加载。提前核对几何与粒子坐标、结果相对路径和可读帧数。界面明确显示本次计算或历史回放 |

界面用同一套项目模型切换自然对流和机械搅拌。先完成 NC 的「项目 → 检查 → 生成粒子 → 运行 → 打开结果」。搅拌先检查真实 F0 回放，然后复用同一调用链跑 Windows F0 短窗。水冷部件显示和热边界选项继续沿用总任务书。至少补测含空格的路径和缺失 STL 的错误提示，有中文路径时测试 Qt、Python 和实际求解器整条链。

## 5. W3 验收和交付记录

| 项目 | PASS 的证据 |
|---|---|
| Windows CPU 环境 | `sycl-ls` 可枚举 CPU，最小 kernel 输出正确，真实 SPHinXsys 小算例推进成功 |
| Windows 三维界面 | 本地窗口实测打开，能显示 STL 及真实 VTP，旋转缩放可用 |
| 自然对流端到端 | 从 Windows GUI 发起本机 CPU 新算，保存实际配置、设备日志、物理时间、结果索引和新帧，重新打开可读 |
| 搅拌 | 真实 F0 历史回放和 Windows F0 新算分别记录。新算通过须有实际 CPU 推进和新生成帧。保留弹性桨和短窗标签 |
| 取消、报错与路径 | 停止不会留下继续计算的子进程，错误退出与取消状态可辨认，测试路径和缺失输入的记录可复查 |
| 开发包验证 | 开发闭环后，在未装完整编译工具链的 Windows 环境试运行。列出 Qt/VTK、CPU SYCL/OpenCL 和 Python 适配层如仍使用时的实际运行依赖，按许可和实测确定随包库与安装前置项 |

首轮目标是 **Windows 界面能打开两套装配和真实结果，并从界面发起一次新的自然对流 SYCL CPU 短跑**。搅拌先交真实历史回放，再补 Windows F0 新算。保留 W0–W3 的通过、失败、未运行记录。每项附实际 Git SHA、构建命令与版本、设备、工况配置、运行日志、结果索引和可用截图。Windows 完成的可共用改动合回 OPHELIE 后，在 3090 Ti 的 Linux 环境复测已有 GPU CLI，核对 Linux 的设备选择与结果输出。

## 可直接粘贴给 Cursor

> 以物理开发机交接的 OPHELIE 提交为 Windows 求解器基线，从该 SHA 建立 Windows 软件工作分支。Linux 精简包用作界面源码、CLI 与结果格式参考。按本文 W0–W3 逐步执行。先验证 Windows SYCL CPU 的最小 kernel 和真实 SPHinXsys 算例，同时试开原生三维视窗。自然对流先做本机粒子准备和等温短跑，再从 GUI 启动真实 CPU 求解。搅拌先验证真实 F0 回放，再补 Windows F0 新算。记录实际使用的提交、设备、构建命令、运行状态和产物。出现阻塞时保留日志，继续不依赖该项的工作。
