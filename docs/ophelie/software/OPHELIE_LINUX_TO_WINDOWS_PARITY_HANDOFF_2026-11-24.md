# OPHELIE Linux → Windows 对齐交接（软件设计 + 物理/Case 记录）

**日期**：2026-11-24  
**目的**：把本轮 Linux 桌面已定型的界面、流程、case schema、CLI 契约与求解器改动一次说清，供 Windows 改成**同外观、同功能、同项目文件**。  
**物理求解器 / case 权威记录**（含合入步骤）：[`OPHELIE_PHYSICS_SOLVER_CASE_CHANGELOG_2026-11-24.md`](./OPHELIE_PHYSICS_SOLVER_CASE_CHANGELOG_2026-11-24.md)  
**求解器 patch**：[`handoff_patches/2026-11-24_nc_thermal_bc_cli.patch`](./handoff_patches/2026-11-24_nc_thermal_bc_cli.patch)

---

## 0. 本轮交付物（甲方预览）

| 项 | 值 |
|---|---|
| 包 | `docs/ophelie/software/linux_src/dist/ophelie-linux-0.2.0-client-preview-16d67c9d0.tar.gz` |
| 大小 | ≈ 80 MB（83706988 字节） |
| SHA256 | `1e83fedbd1ee29506fd1d1fc66546828aaccb69443f4f85398fe68750a96d86e` |
| 用法 | `tar xf … && cd ophelie-linux-* && ./启动OPHELIE.sh` |
| 密码 | **不进包**。仅本机 `QSettings(OPHELIE/ColdCrucibleDesktop)` → `security/password_sha256`（Linux 典型路径 `~/.config/OPHELIE/ColdCrucibleDesktop.conf`） |

服务器端归档已 `sha256sum -c` 通过。本机浏览器/SCP 下载是否完整：请用同哈希校验下载副本。

---

## 1. 产品形态（两平台必须一致）

**一个产品、一套项目格式、两套发行包。**

| 层 | Linux 现状 | Windows 应对齐 |
|---|---|---|
| 桌面源 | `linux_src/desktop/`（Qt5/VTK 接线版） | 正式共享源优先 Windows Qt6 行为，把本轮 **UI 语义/字段/流程**迁入共享层 |
| 求解入口 | `coldcrucible-solver`：`info/validate/prepare/run/inspect-run` | 同一契约；Windows 可先适配包一层再逐步直连 |
| 项目文件 | `case.json`，`schema_version: ophelie-case-2026-11-21` | 同 schema、同键名、同单位（内部 SI） |
| 运行产物 | 每次独立 `runs/<stamp>/`：`effective-case.json`、`events.ndjson`、`summary.json`、`result-index.json`、VTP | 互开结果 |
| 后端 | Linux：`nvidia_sycl_gpu` / CPU；无 GPU 选 GPU → **报错不静默降级** | Windows：SYCL CPU；设备选择文案可平台化，语义一致 |

---

## 2. 界面结构与中文术语（Windows 照抄语义）

### 2.1 顶层

- 工况切换：**自然对流** / **机械搅拌**（`case_box_`）
- 后端：**GPU (NVIDIA SYCL)** / CPU（顶栏 + 计算页可同步）
- 主 Tab：**前处理** | **计算** | **后处理**

### 2.2 参数子 Tab（前处理区）

| Tab | 关键控件 / case 字段 |
|---|---|
| **基本** | 熔体高度、初始温度 T0、**加热模式**、吸收功率、dp、结束时间、**后处理帧间隔**、后端、转速/桨高/爬坡（搅拌）、**冷却边界** + h/ε/Tcool |
| **材料** | σ、μ、ρ、cp、k、β；线圈 f、I |
| **几何** | 坩埚内径、几何模式、装配 STL 角色树 |
| **高级** | 松弛步数、**前处理松弛 VTP 间隔（步）【仅前处理】**、hydro settle、显示用线圈/水冷 dp、**访问密码** |

### 2.3 加热模式（`heating.mode`）

| UI 文案 | case 值 |
|---|---|
| 无加热 / 等温 | `none` |
| 电磁加热 | `spatial_frozen_q` |
| 规定体积热 (非 EM) | `prescribed_volume_heat` |

选电磁加热时 UI 会提示：演示升温宜配「绝热」冷却（见下）。

**参数灰显（`applyHeatingModeUi`，Windows 必须一致）**

功率 / 频率 / 电流放在**基本页、加热模式下**（不要只藏在材料页，否则切换时看不见灰显）。

| 模式 | 熔体吸收功率 | 线圈频率 / 电流 | 电导率 σ（材料页） |
|---|---|---|---|
| `none` | 灰 | 灰 | 灰 |
| `prescribed_volume_heat` | 可编辑 | 灰 | 灰 |
| `spatial_frozen_q` | 可编辑 | 可编辑 | 可编辑 |

切换回电磁时若 f/I/P 为空则填演示默认；灰显控件的数值仍写入 case，便于再切回。冷却边界灰显逻辑独立（仅 `french_natural` 可改 h/ε/Tcool）。

### 2.4 冷却边界（本轮新增，Windows 必跟）

| UI 文案 | `thermal.boundary_mode` | 求解器 |
|---|---|---|
| 文献水冷 / french natural（默认） | `french_natural` | `--thermal-bc=french-natural` + `--h-side=` 等 |
| 绝热（无壁面散热） | `adiabatic` | `--thermal-bc=adiabatic` |
| 等温壁（边界钉在 T0） | `isothermal_wall` | `--thermal-bc=isothermal-wall` |

仅 `french_natural` 可编辑：`h_side_W_m2K`(300)、`h_bottom`(35)、`h_free`(20)、`emissivity`(0.8)、`t_cool_K`(300)。切换模式填预设。  
**勿与 Doc232 `--doc232-adiabatic-heat` 混淆**：后者关扩散/浮力的旧 gate；桌面绝热是保留 EM+导热+流动的壁面绝热。

### 2.5 帧数语义（易混，两边文案必须一致）

| 控件 | case 键 | 含义 |
|---|---|---|
| **后处理帧间隔（秒）** | `run.output_interval_s` | 求解结果 VTP 间隔；`state-record-interval` |
| **前处理松弛 VTP 间隔（步）【仅前处理】** | `numerics.relax_vtp_every` | **只**给 prepare/松弛写中间 VTP，**不是**结果帧数 |

「检查输入」汇总里也要写清「仅前处理，非结果帧」。

### 2.6 流程（两案相同骨架）

1. 选工况 → 填项目名  
2. **检查输入** → 弹出「前处理信息汇总」（几何/粒子/冷却/加热等）  
3. **生成粒子**（prepare）→ 进度/日志在前处理页  
4. 计算页再检查 → **开始** → 监控（时间步 / 曲线 / 日志）→ 可停止  
5. 后处理：打开本次或历史 run，色标/剖切/导出  

搅拌案额外：可关「启用机械搅拌」按无桨跑（甲方允许）；桨相关参数随开关灰显。

### 2.7 密码（行为一致、存储按平台）

- SHA-256 hex 存本机用户配置，**永不写入 case / 发行包 / 项目目录**  
- Org/App：`OPHELIE` / `ColdCrucibleDesktop`，键：`security/password_sha256`  
- 未配置 → 不拦启动；高级页可设置/修改  
- 连续解锁失败上限：5  

---

## 3. Case schema 要点（跨平台项目互开）

权威示例：`linux_src/examples/natural-convection/case.json`  
搅拌：`linux_src/examples/mechanical-stirring/case.json`

### 3.1 本轮 `thermal` 扩展（保留 `t_initial_k`）

```json
"thermal": {
  "boundary_mode": "french_natural",
  "h_side_W_m2K": 300,
  "h_bottom_W_m2K": 35,
  "h_free_W_m2K": 20,
  "emissivity": 0.8,
  "t_cool_K": 300,
  "t_initial_k": 1273.2,
  "t_initial_status": "provisional"
}
```

兼容读：`cooling_mode` ≡ `boundary_mode`；别名 `water-cooled`/`robin` → french-natural。

### 3.2 其它常用块（勿改键名）

- `assembly.roles` + `stl_unit`（mm）  
- `heating`：`mode`、`melt_absorbed_power_W`、`frequency_Hz`、`coil_current_A`…  
- `material`：法语表物性键  
- `numerics`：`dp_m`、`relax_steps`、`relax_vtp_every`、`prepare_bodies`、显示用 `display_dp_*`  
- `run`：`backend`、`end_time_s`、`hydro_settle_s`、`output_interval_s`、`profile`  
- `stirring`：`enabled`、`rpm`、`paddle_lowest_height_m`、`omega_ramp_s`、`mechanics_mode`  

单位：内部一律 SI；UI 可显示 mm/℃，存盘换算回 SI。

---

## 4. CLI / `run.py` 契约（物理与软件共用规则）

入口：`linux_src/coldcrucible_solver/run.py`（及 `bin/coldcrucible-solver`）。

### 4.1 NC 电磁加热稳定配方（Doc242）

当 `heating.mode ∈ {spatial_frozen_q, prescribed_volume_heat}` 且吸收功率 > 0：

- 强制 `--doc223-paper-flat-slip-top`（无则易触 `U_max_above_0p05_blowup_gate`）  
- `--spatial-frozen-q`、`--em-control=fixed-power`、`--target-absorbed-power=`  
- `--thermo-em-coupling=periodic`、`--em-update-interval=`、`--enable-thermal-diffusion`  
- **`hydro_settle = max(case.hydro_settle_s, 1.0)`**  
- **尊重** `run.output_interval_s`（已撤销曾用的 `end_time/4` 粗化）  
- 调用 `_append_thermal_bc_flags`  
- `effective-case.json` 写入 `thermal_boundary`、实际 settle/interval  

### 4.2 帧收集

同时收集本次 run 的 `output/` 与运行期出现的 `output_backup/`（双 SPHSystem 启动会 rename）。

### 4.3 能量账备忘（产品说明可用）

文献水冷默认 h_side=300 等 → 约 15 kW 焦耳热时常 **总散热 ≫ 加热**（曾见 ~57 kW vs 15 kW），整体降温是物理结果。甲方要「看见升温」→ UI 引导选 **绝热** 或加大吸收功率 / 降 h。

---

## 5. 物理求解器改动（必须有记录；物理机合入）

详见 changelog；此处只钉结论：

| 变更 | 位置 |
|---|---|
| 新 CLI `--thermal-bc=` / `--h-*=` / `--emissivity=` / `--t-cool=` | NC `…_frozen_q.cpp` |
| 与 Doc232 C 正交；Doc232 仍优先 | 同上 |
| 日志 `[ophelie][thermal-bc] mode=…` | 同上 |
| Patch 文件 | `handoff_patches/2026-11-24_nc_thermal_bc_cli.patch` |
| case + run.py + GUI | 软件仓已合；物理仓 binary 需按 changelog §5 重编 |

**未改 C++、但 EM 路径依赖的既有 flag**：`--doc223-paper-flat-slip-top`、spatial-frozen-q / fixed-power / periodic coupling 等——物理 binary 必须已支持。

物理机回传：分支名 + SHA、含 `[ophelie][thermal-bc]` 的 solver.log、冲突处理说明。

---

## 6. 桌面源码地图（迁 Windows 时对照）

| 文件 | 职责 |
|---|---|
| `desktop/src/MainWindow.cpp` | 三主 Tab、参数 Tab、冷却/加热 UI、检查汇总、prepare/run 编排 |
| `desktop/src/ProjectModel.*` | case.json 读写；含 `thermalBoundaryMode` / `thermalH*` / `outputIntervalS` / `vtpEvery` |
| `desktop/src/PasswordDialog.*` | 密码门；仅 QSettings |
| `desktop/src/SolverProcess.*` | 调 `coldcrucible-solver` 子进程、停止 |
| `desktop/src/VtkViewWidget.*` | 装配/结果 VTK |
| `desktop/src/MonitorPlotWidget.*` | 监控曲线 |
| `desktop/src/SplashDialog.*` | 启动画面 |
| `packaging/make_linux_bundle.sh` | 解压即用包；**勿**打入 config/密码 |

---

## 7. Windows 对齐检查清单（建议按此验收）

- [ ] 主 Tab / 参数 Tab / 中文文案与 §2 一致  
- [ ] `thermal.boundary_mode` 三模式 + 系数灰显逻辑  
- [ ] 「后处理帧间隔」≠「前处理松弛 VTP」文案防混  
- [ ] 同一 `case.json` Linux↔Windows 互开、改一个共同参数再互开  
- [ ] EM 路径：flat-slip + settle≥1s + 尊重 `output_interval_s`（经共享 CLI 或等价 argv）  
- [ ] 密码只进本机用户配置，发行包/项目无哈希  
- [ ] 结果目录四件套 + VTP 互开  
- [ ] 物理 binary 含 `--thermal-bc`；adiabatic 短跑 loss≈0、T 不无故猛降  

---

## 8. 已知缺口 / 勿过度承诺

- 搅拌 F1 EM、长期物理定量、干净机 GPU 包：按证据单列，未测不写 PASS  
- 甲方包含 `nc_run` / 搅拌 F0 能力；**F1 未打进本预览包**  
- Linux 桌面当前为交接用 Qt5 接线；正式共享源以 Windows Qt6 + 本手记语义为准合并  
- worktree 与 `/home/ubuntu/SPHinXsys` 的 frozen_q.cpp 行号可能偏移，合入以 patch + changelog §1.2 三插入点为准  

---

## 9. 一句话给甲方 / 对内

**解压 `./启动OPHELIE.sh` 即可试两案；密码不会随包装走；电磁演示升温请用「绝热」冷却；结果帧看「后处理帧间隔」，高级里的 VTP 步数只服务前处理。**
