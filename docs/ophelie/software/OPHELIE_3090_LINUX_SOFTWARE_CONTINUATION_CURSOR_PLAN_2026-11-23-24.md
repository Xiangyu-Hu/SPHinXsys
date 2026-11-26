# OPHELIE RTX 3090 Linux 桌面软件接续与 Windows/Linux 统一验收任务书

初版 2026-11-23，2026-11-24 按 3090 Ti 正式交接修订

执行对象：连接用户身边 RTX 3090 的 Cursor。该机器目前承担 OPHELIE 物理开发。  
本轮交付：在独立 Linux 软件工作区直接重建并推进桌面软件，在本机 Ubuntu 图形会话实测两案，制作可复测的 Linux 发行包。

## 0. 开工决策、输入和职责

**3090 已可开工。** 3090 Ti 已恢复连接并上传成果，用户已在 3090 拉取最新 EM-Biot 分支。先核对交接软件目录和实际提交。**交付一个 OPHELIE 产品、一套共享桌面源码和项目格式、两套平台发行包。** Windows 保持 SYCL CPU，Linux 优先验证 NVIDIA SYCL GPU，显式 CPU 选项以该发行构建的实际验证结果为准。

| 输入 | 用途 |
|---|---|
| 仓库内 `docs/ophelie/software/linux_src/` | 3090 Ti 最新交接，提供可复建的 Qt5/VTK 源码、Python CLI 适配、示例和 Linux 打包脚本 |
| Windows 软件总结与实际桌面源码 | 以现有 Qt6/VTK Windows 产品行为为界面和功能基准。取得本轮 Windows 桌面的实际提交或补丁后，复用其共享实现 |
| 3090 Ti 历史精简包 | 用于历史对照，或当前分支缺文件时核查来源 |
| 3090 当前物理分支、实际提交和已验证预设 | 供选择可复跑的物理基线。物理未提交工作保留在现有工作区 |
| 甲方自然对流及搅拌交接数据 | 按物理版本选用相应 STL、配置、物性和有效预处理。历史帧与本机新算分别记录 |

参考：[3090 Ti 最新交接](https://chatgpt.com/library?file_id=libfile_d120b0cf54388191ba7e41ec7875f6dc&account_id=personal) · [总任务书](https://chatgpt.com/library?file_id=libfile_9d8f3991c3c481919d89cf1a0c593be6&account_id=personal) · [230 Linux 软件验收任务](https://chatgpt.com/library?file_id=libfile_35edbed0b9c48191a04d6f5d81e6d8f5&account_id=personal) · [Windows 软件总结](https://chatgpt.com/library?file_id=libfile_b5e5a299beb88191a6fb7c2e2e4a59f7&account_id=personal) · [3090 Ti 历史精简包](https://chatgpt.com/library?file_id=libfile_4fff34e55c3881918d4f602b392097e7&account_id=personal) · [237 物理开发任务](https://chatgpt.com/library?file_id=libfile_ddaadb4e8af08191a589adbe568201f7&account_id=personal)

最新交接只涉及 `docs/ophelie/software/**`。NC 新算和搅拌 prepare 在 3090 Ti 曾完成，实际采用的 summary、Reload 和大批 VTP 未随源码入库，F0 新算与桌面交互仍需 3090 实测。STL 和物性使用本机授权资产，Reload 和新结果在本机生成。用历史帧进行回放时保留来源。
## 1. R0｜保护物理工作并创建独立分支

1. 确认正在操作的确是用户身边的 RTX 3090 和现有 OPHELIE 仓库。记录 `hostname`、`nvidia-smi`、`git status --short --untracked-files=all`、`git worktree list` 和当前物理 HEAD。物理机的工作区可能含未提交改动，保存其现状，所有软件构建和试跑用单独路径。
2. 以 3090 已有、已提交且能复跑的 OPHELIE 物理版本为软件基线。先确认该提交具备两案所需的粒子准备与求解入口。现有物理 WIP 如有软件要用的功能，从物理侧取得独立的已验证提交或明确补丁，再单独验证。若当前 HEAD 含不稳定改动，选择本机已有的较早已验证提交，并记录对应预设。
3. 在同一个仓库旁另建软件 worktree。使用核实后的物理 SHA 及新目录替换占位符。若软件分支已经存在，检查关联目录和提交，并接着已有工作推进。

```bash
git worktree add -b ophelie-software-linux-3090 <software-worktree-dir> <verified-physics-sha>
```

4. 核对当前物理分支是否已经含交接内容。交接里的 `ophelie-linux-3090ti-handoff` 是建议分支名，`832dbc782` 是共同基线。用实际 Git 记录确认交接 SHA。目录已存在时直接检查和使用。仅当最新 EM-Biot 分支缺少相关内容时，才从已核实的交接分支选取提交，在软件 worktree 合入。
5. 检查 `linux_src/examples/` 下的资产相对软链接。复制到 staging 或移动源码时，按目标布局验证链接，必要时重新映射或将获准资产实际带入。构建和运行输出目录独立于物理 worktree 与 Git 源码目录。
6. 查找与 11 月 23 日 Windows 总结对应的源码版本。若改动尚在 Windows 的 `ophelie-windows` 工作树，取得桌面源码提交、补丁或带来源的源码快照。至少包含 `MainWindow`、`CaseProject`、`ParamPanel`、`SolverProcess`、`VtkViewWidget`、`MonitorPlotWidget`、界面资源及相关构建配置。Windows 源码未到时先复建 Linux CLI、跑 GPU 短窗及桌面冒烟，功能迁移与同源验收待其源码到位后完成。

## 2. R1｜用 3090 本机环境复建 Linux GPU

- 记录 Ubuntu、GPU、驱动、oneAPI/Codeplay/CUDA、CMake/Ninja、编译器、vcpkg 或系统依赖、Qt 和 VTK 的实际版本，保留 `nvidia-smi` 和初始化环境后的 `sycl-ls`。以物理机已能运行 OPHELIE 的工具链为起点。确认实际 CUDA Toolkit 和设备目标，再用新的构建目录重编。保留真实配置命令、目标名和可执行文件路径。
- 交接的 Qt5/VTK 桌面用于 3090 初次检查 OpenGL 和 GPU 按钮链路。正式共享界面优先沿用 Windows 的 Qt6 Widgets/VTK，并用 Qt6 同主版本构建且启用 Qt 集成的 VTK 在 Linux 重编。若暂时只有 Qt5/VTK，先走硬件冒烟，或通过共享源码的兼容层验证，按实际状态记录同源桌面构建。
- 在软件 worktree 根目录确认 `docs/ophelie/software/linux_src/bin/coldcrucible-solver` 及同目录的两份示例配置。核对 `OPHELIE_REPO_ROOT`、`OPHELIE_BUILD`、`OPHELIE_SOLVER` 与 `OPHELIE_EXAMPLES_ROOT` 的实际支持和覆盖规则。实际适配层可能有 `OPHELIE_BUILD` 或逐目标覆盖；按本次源码确认环境变量和原生程序位置。先用 `info` 和 `validate` 检查接线，再做真实 GPU 短跑，GPU 枚举作为环境证据，真实后端以运行记录为准。

| 回归 | 本轮执行与留证 |
|---|---|
| NC 自然对流 | 与交接同口径的等温静水或当前已验证的最小 NC 预设。真实地 prepare、read Reload、run 并输出时间、粒子和 VTP/CSV。核对进度与实际 GPU |
| 搅拌 F0 | 轴、旋向、浸没、壁面与弹性桨预处理。执行 `elastic_driven` 短窗，记录真实桨相位变化、固体/流体实际后端与帧。钢件亚步慢时用已验证的短窗，历史 VTP 可先供界面复查 |
| 加热 NC / F1 | 仅启用当前候选求解器支持的模式。固定温场、规定体积热、EM 冻结空间 Q 各自标记。EM 接入后核对实际生效的参数与热源来源、阶段日志、计算输出和吸收功率口径 |

建议先用 SSH 做一次 NC 的全套 CLI，再对 F0 使用同样的顺序。下列示意使用已有适配层参数。具体预设路径和 prepared 实际指纹目录按命令输出核对。

```bash
./docs/ophelie/software/linux_src/bin/coldcrucible-solver info --json
./docs/ophelie/software/linux_src/bin/coldcrucible-solver validate --config <case.json>
./docs/ophelie/software/linux_src/bin/coldcrucible-solver prepare --config <case.json> --output <prepared-root>
./docs/ophelie/software/linux_src/bin/coldcrucible-solver run --config <case.json> --prepared <prepared-fingerprint-dir> --output <new-run-dir>
./docs/ophelie/software/linux_src/bin/coldcrucible-solver inspect-run --run-dir <new-run-dir>
```

记录输入校验和、预处理版本、实际设备与后端、有效配置、结果索引、退出状态和真实物理时间。CLI 与 GUI 对照使用相同输入，保留数值量的合理容差。搅拌短窗与 2π 整圈独立记账。甲方电源输入、EM 计算的熔体吸收功率、规定热源功率逐项保留来源。第 237 轮物理开发中的背景流与 EM 几何功率等专项状态，以对应物理回归证据为准。

## 3. R2｜收敛为一套跨平台桌面源码

1. **确定唯一桌面源码目录。** 以已做成试用版的 Windows 桌面源码、资源和交互为起点，优先整理到正式 `software/desktop/`，实际共同目录以仓库现状确定。3090 Ti 的 `docs/ophelie/software/linux_src/desktop/` 用于接线和迁移对照。选定共同入口后，让 Windows/Linux 正式构建都指向它。历史快照保留来源和用途。
2. **共享项目和 UI，隔离平台细节。** 产品名、图标、导航布局、中文术语、项目保存、装配树、参数校验、日志、真实时间步和残差、VTP 回放与色标、导出沿用共享实现。将启动入口、设备选择、可执行文件与库路径、进程停止和发行脚本放到平台适配。两案用各自甲方装配、测点和材料，水冷部件显示独立于求解选项。
3. **统一 GUI 调用契约。** 共享界面通过同一个进程入口描述调用 `info / validate / prepare / run / inspect-run`。Linux 复用已交接的 `coldcrucible-solver`。Windows 现有直接调用求解器的 argv 映射可先由平台适配包起来，逐步对齐契约，保留当前可用启动方式供回归。配置中共用工况字段、单位、默认值、兼容规则。设备、可执行文件和输入根路径使用平台覆盖。旧 Windows/Linux 样例项目如有差异，提供明确的向后兼容读取或迁移说明。
4. **统一结果和状态。** 保存 `effective-case.json`、`events.ndjson`、`summary.json`、`result-index.json`。每个运行独立目录。实时监控读取本次事件，EM 阶段单独显示，旧 CSV 用于历史回放。停止应作用到实际求解进程并检查残留。保留真实帧时刻、单位和字段，有 `VonMisesStress` 才提供相应色标。
5. **核对物理能力。** 先对比两案在两个平台的有效配置和受支持模式。Windows 的 NC 功率同步、F1 EM 接入按当前 Linux 物理版本核对。固定温场、规定体积热和 EM 冻结空间 Q 独立标识，同一入口依据实际 solver capability 决定是否可用。测试按已验证预设开展，CPU/GPU 数值和速度差异按相应容差对比。

### R2.1｜平台一致性验收

| 对照项 | 要提交的证据 |
|---|---|
| 源码和版本 | 两平台发布候选构建记录同一共享源码提交。另记平台构建配置、后端、依赖、资产版本 |
| 界面与操作 | 两平台用同一份演示脚本打开 NC 与搅拌，核对入口、装配树、参数面板、时间步/日志、色标、结果和停止反馈，分别留截图或录屏 |
| 项目互开 | 同一份项目在两平台打开，编辑一个共同参数，保存后在另一平台重开。检查相对路径、可用资产与实际生效配置 |
| 结果互开 | 两平台互开至少一套有索引和真实帧的可携带结果。核对时间轴、字段、单位、来源和历史回放状态 |
| 本机计算 | Linux 以 3090 新算验收，Windows 用同一共享版本复测 CPU。分别检查实际设备、退出状态和结果字段，明确尚未验证的模型能力 |

迁移迭代中可先完成 Linux 一侧。缺少 Windows 源码、Windows 复测或真实交叉样本时，分别记为待补，统一发布结论以共享源码构建与实机对照通过为准。

## 4. R3｜SSH 开发与 Ubuntu 本地图形验收

| 谁执行 | 在哪里 | 怎么验收 |
|---|---|---|
| Cursor | Remote SSH，3090 新 worktree | 编译、CLI 测试、准备项目、定位日志，提供当前可执行文件或启动器的准确路径和启动命令 |
| 用户 | 3090 自己的 Ubuntu 图形桌面，打开本地终端 | 运行上一步的实际启动器，确认 Qt/VTK 窗口和 OpenGL 视窗可用。在本地选项目并点击开始，给 Cursor 回传截图或运行目录 |
| Cursor | Remote SSH，同一台 3090 | 检查本次设备、求解日志、时间推进与结果，修复后重新构建并提示关闭旧窗口再启动新版本 |

从 NC 先做一遍「打开 → 旋转/剖切 → 改一个已支持参数 → 检查 → 新生成粒子 → 启动 GPU 短跑 → 查看/导出 → 关闭重开」。再用搅拌历史帧检查回放，接着从 GUI 发起真实 F0 短跑。补测停止、缺桨/缺 STL、旧结果重开、项目移动及路径含空格等操作。用 230 文档 A01–A15 的编号记录 PASS、FAIL、BLOCKED、NOT_RUN 及证据。SSH 下的 CLI 结果可独立验收，交互验收从桌面实测后记录。

## 5. R4｜发行包复测与回传

- 复用 Linux 打包骨架，生成已编译 GUI、适配层、原生求解器、运行依赖及两案示例的 stage 和归档。核对 Qt 平台插件、VTK、SYCL/UR、CUDA adapter 和动态加载项。NVIDIA 驱动由目标机提供。检查安装路径、只读安装目录和可写工作目录，发行启动入口包含所需运行时设置。
- 用干净环境验证实际 GPU 设备、基本图形能力、两案 CLI 与 GUI 短跑及结果。记录实测环境和依赖来源。若目前仅有本机开发环境，先验证发行包的相对路径和独立工作目录，把干净机独立性状态据实记录。
- 回传软件分支 SHA、物理基线 SHA、3090 Ti 交接 SHA、Windows 桌面来源及共享源码提交、跨平台验收记录、构建和本地启动命令、两案配置/日志/结果索引、桌面截图、A01–A15 验收表、归档校验和及已知缺口。

**接到任务后先做**：在 3090 上创建独立 worktree，检查本机 OPHELIE 物理基线及 Qt/VTK，用仓库内 `linux_src` 接线，运行一次本机 NC GPU 短算和本地桌面冒烟。同时定位 Windows 桌面源码，随后共同构建与对照。

**首个现场节点**：3090 Ubuntu 桌面启动 Qt/VTK 软件，能从界面启动 NC GPU 新算并打开新结果，能回放真实 F0。**本轮完成**：GUI 也完成 F0 新算短跑，两个项目均可操作和追溯，发行包在可用目标环境完成复测。未实测的 EM、整圈、长期物理结果或干净目标环境按各自证据列出。

**统一交付判据**：Windows 和 Linux 两个发行包由同一共享桌面源码提交构建，通过 R2.1 操作和文件兼容对照。
