# OPHELIE Windows Cursor 续作交接（接 Linux 2026-12-04）

> **给 Windows 上 Cursor / 代理的唯一入口说明。**  
> 先读完本文再改代码。旧文 `OPHELIE_LINUX_TO_WINDOWS_PARITY_HANDOFF_2026-11-24.md` 仍有效（主工况 UI/schema）；**本文件覆盖其后新增的验证菜单与必须跟上的行为。**

---

## 0. 一句话目标

在 Windows 上做出与 Linux **同菜单、同 case.json、同 CLI 契约、同验收口径** 的 OPHELIE 冷坩埚桌面软件，使甲方能在 Windows 上打开「专项算例」、prepare/run、看 `validation_report.json`。  
Linux 侧已在分支 `feature/EM-Biot-Savart`、commit **`32e18dbc7`** 合入最小可重建集；你从该 commit 拉齐后继续 **Windows 构建 / 打包 / 冒烟**，不要重做 Linux 已验收的物理结论。

---

## 1. 从哪里开始（必做）

```text
git fetch origin
git checkout feature/EM-Biot-Savart
git pull
git rev-parse HEAD   # 期望含 32e18dbc7 或其后代
```

仓库：`https://github.com/Xiangyu-Hu/SPHinXsys`  
权威树（本轮）：`docs/ophelie/software/linux_src/` + `tests/extra_source_and_tests/`（共享求解器与验证二进制源）

**不要**把 Linux 的 `dist/`、`docs/ophelie/handoff/acceptance_*`、法国 ops_matrix `runs/` 当产品源去搬；那些是本机结果，已 gitignore。

---

## 2. Linux 本轮已经做完什么（你不要重复发明）

### 2.1 产品能力

| 能力 | 位置 | 说明 |
|---|---|---|
| 主工况 NC / 搅拌 | `examples/natural-convection/`、`mechanical-stirring/` | Doc248；刚体桨默认 |
| **专项算例菜单** | 桌面顶栏第二下拉 `validation_box_` | 标签不写「验证」；选中后参数面板只读 |
| Python CLI | `coldcrucible_solver/`：`validate` / `prepare` / `run` | 验证路径走 `validation.py` |
| 打包（仅 Linux） | `packaging/make_linux_bundle.sh` | 版本曾打 `0.2.2-validation-20261204`；Windows 需自有打包 |

### 2.2 专项算例清单（须全部出现在 Windows UI）

见 `linux_src/VALIDATION_MENU.md`。文件夹均在：

`docs/ophelie/software/linux_src/examples/validation/<id>/case.json`

| UI 标签 | folder | 后端默认 | 备注 |
|---|---|---|---|
| 冷坩埚搅拌 EM | `french_stirring_em` | `nvidia_sycl_gpu` | 需 STL+σ/T CSV（已在 commit 内） |
| TEAM7 A-phi | `team7_aphi` | GPU | 需 prepare Reload；四项 L2≤10% |
| 圆柱趋肤 | `analytic_cylinder` | GPU | |
| 方腔自然对流 | `dvd_cavity` | GPU | argv 用 `--out`（**不是** `--out-json`） |
| 方腔加热 | `cavity_heating` | GPU | `--thermal-1d --out` |
| Zheng 共轭换热 | `zheng_fig12` | GPU（配置已统一） | 二进制常来自独立 CPU/FSI build；Windows 按本机工具链解析 `paths.py` |
| 内域粘性二阶 | `order_viscous` | GPU | `fit_slope ∈ [1.8,2.2]` |
| 内域导热二阶 | `order_heat` | GPU | 同上 |
| FZG 机械搅拌速度 | `fzg_typec_piv` | GPU | 后处理 `compare_pinion_piv.py`；小轮 L2≤10% |

客户指南（md）：`docs/ophelie/tests/Validation_Cases_Client_Guide_zh.md`

### 2.3 Linux 本机验收结论（供对照，非 Windows 必复跑全集）

- order viscous / heat：slope ≈ 1.98 / 1.93 → PASS  
- cavity / DVD / cylinder：PASS（必须 GPU）  
- TEAM7 max L2 ≈ 9.74% → PASS  
- FZG pinion L2 ≈ 7.82% → PASS  
- 法国搅拌 **菜单短跑**与 **ops matrix 8 案长跑**是两回事；8 案结果在服务器本地，**未**进 git。

### 2.4 硬约束（Windows 必须遵守）

1. **默认后端 `nvidia_sycl_gpu`。禁止把验证 case 改回 `sycl_cpu`「图省事」。**  
   Linux 上 SYCL CPU 对该树二进制会 `No kernel named …`。Windows 若暂无 NVIDIA SYCL GPU：  
   - UI 仍保留 GPU 选项语义；  
   - 无设备时 **报错退出，禁止静默降级到 CPU**（与 `coldcrucible_solver/backend.py` 一致）；  
   - 仅在你方明确支持的 Windows SYCL CPU 工具链下，才允许单独文档化的 CPU 路径，且 **不要改仓库里 case.json 的默认 backend**。
2. DVD/方腔加热 CLI：`--out validation_report.json`，不要 `--out-json`。  
3. 法国搅拌菜单依赖已入库输入：  
   - `docs/ophelie/reference/doc251_handoff/geometry/glass-z_H215.stl`  
   - `…/stirring_paddle_d340_envelope_ASSUMED_H215.stl`  
   - `docs/ophelie/reference/doc256_iv_stir_handoff/inputs/sigma_rz_FigIV18_mid.csv`  
   - `…/T_rz_FigIV18_mid_surrogate.csv`  
   - Qmax 后处理：`docs/ophelie/reference/doc247_longrun_four_cases/02_fr_stir/analyze_doc250_s0_qmax_from_log.py`
4. Rushton Si1000：**仍延期**，不要加回菜单。

---

## 3. 源码地图（Windows 改哪里）

| 层 | 路径 | 你要做什么 |
|---|---|---|
| 桌面（Linux 接线版） | `docs/ophelie/software/linux_src/desktop/` | **语义源**：`MainWindow.cpp` 的 `validation_box_`、后端、只读面板。若 Windows 正式源在别的 Qt6 树，把**同等 UI/流程**迁过去，不要只抄皮肤。 |
| CLI / 验证调度 | `linux_src/coldcrucible_solver/` | 整包可复用（纯 Python）。重点：`validation.py`、`paths.py`、`backend.py`、`progress_parse.py`。 |
| 案例 | `linux_src/examples/**/case.json` | 原样使用；Windows 打包时拷进包内 `examples/`。 |
| 原生求解器 | `tests/extra_source_and_tests/…` | 用 Windows + oneAPI/SYCL（或你们既定工具链）编译与 Linux 同名目标；`paths.py` 的 `binary_key` → 路径映射要在 Windows 下可解析（可用环境变量 `OPHELIE_BUILD`）。 |
| Linux 打包脚本 | `packaging/make_linux_bundle.sh` | **不要**当 Windows 安装器；对照它「打进包的二进制/examples/参考 CSV」清单，写 `pack_windows` 等价物。 |

共享物理头文件/算例 cpp 的本轮改动已在 `32e18dbc7`（法国搅拌、耦合、client stir 等）。Windows 编译同一目标即可，勿从旧分支挑补丁。

---

## 4. Windows 你需要接着做的事（按序）

### P0 — 拉齐与可编译

1. 检出 `feature/EM-Biot-Savart`（含 `32e18dbc7`）。  
2. 确认本机有：Qt（你们正式版 Qt6）、VTK、Python3、Intel oneAPI / Codeplay 等既定 SYCL 栈、NVIDIA 驱动（若走 GPU）。  
3. 配置 `OPHELIE_BUILD`（及如需要的 Zheng 独立 build 根）指向 Windows 编译输出，使 `coldcrucible-solver info` 能列出验证 `binary_key`。  
4. 编译至少：  
   - 桌面可执行文件  
   - `val_dvd` / `val_order_*` / `val_cylinder` / `val_fzg` / `val_french_stir`(+relax) / `val_team7` / `val_zheng` 对应目标  

### P1 — 契约冒烟（每个专项至少 validate；能跑的再 run）

```bat
set PYTHONPATH=docs\ophelie\software\linux_src
python -m coldcrucible_solver validate --config docs\ophelie\software\linux_src\examples\validation\dvd_cavity\case.json
python -m coldcrucible_solver validate --config docs\ophelie\software\linux_src\examples\validation\french_stirring_em\case.json
```

优先短案：`order_viscous`、`order_heat`、`cavity_heating`、`dvd_cavity`、`analytic_cylinder`。  
长案（TEAM7 / FZG / french）在 GPU 与时间允许时再跑；逻辑与 Linux 相同。

### P2 — UI 对齐

- 顶栏：**主工况** + **算例**下拉（九项专项 +「无」）。  
- 选专项 → 参数只读；prepare/run 走 validation 路径。  
- 后端默认 GPU；选 GPU 但设备不可用 → **错误提示，不静默改 CPU**。  
- 后处理能读 `validation_report.json` / metrics（FZG 曲线若 Linux 已接，Windows 同等接）。

### P3 — Windows 发行包

对照 Linux bundle 内容清单打 zip/msi（名称自定），至少包含：

- 桌面启动器 + `coldcrucible-solver` 启动脚本  
- `coldcrucible_solver` 模块  
- `examples/natural-convection`、`mechanical-stirring`、`examples/validation/*`  
- 验证二进制 + 法国 STL/CSV + FZG compare 脚本 + TEAM7 参考 CSV（见 `make_linux_bundle.sh` 拷贝列表）  
- **禁止**打入密码 / `ColdCrucibleDesktop.conf`

### P4 — 验收记录

写短报告：哪些 case `validate/run` 通过、GPU/CPU 实际设备、与 Linux 差异（路径、二进制名、耗时）。  
**不要**把未跑通写成 PASS。

---

## 5. 明确不在你范围内（除非甲方改需求）

- 重跑/上传法国 ops matrix 8 案长跑结果（本机 3 GB；无 GlassBody 时序 VTP）。  
- 修改验收阈值（Qmax 10%、TEAM7 10%、FZG 10%、二阶 1.8–2.2）。  
- 把验证默认 backend 改成 CPU。  
- 恢复 Rushton 菜单。

---

## 6. 给 Windows Cursor 的开场提示词（可复制）

```text
你在 Windows 上续作 OPHELIE 冷坩埚桌面软件。
请先阅读并严格遵循：
docs/ophelie/software/OPHELIE_WINDOWS_CURSOR_CONTINUATION_2026-12-04.md
基线分支 feature/EM-Biot-Savart，commit 32e18dbc7（或其后代）。
任务：把 Linux 已有的验证菜单 + coldcrucible_solver 验证路径 + case.json 完整接到 Windows 构建与打包；
默认 nvidia_sycl_gpu，禁止静默 CPU 降级；DVD 使用 --out 而非 --out-json。
先报告：当前仓库 HEAD、能否 import coldcrucible_solver、已编译出哪些 val_* 二进制，再按文档 P0→P3 推进。
```

---

## 7. 联系上下文

| 项 | 值 |
|---|---|
| Linux 完成日 | 2026-12-04 |
| 推送 commit | `32e18dbc7` |
| 分支 | `feature/EM-Biot-Savart` |
| 旧 UI 对齐手记 | `OPHELIE_LINUX_TO_WINDOWS_PARITY_HANDOFF_2026-11-24.md` |
| 验证菜单 | `linux_src/VALIDATION_MENU.md` |

若 Windows 正式桌面源不在 `linux_src/desktop/`，以「语义对齐 + 共享 Python CLI + 同 case.json」为准合并；冲突时 **专项算例行为以本文件与 `validation.py` 为准**。
