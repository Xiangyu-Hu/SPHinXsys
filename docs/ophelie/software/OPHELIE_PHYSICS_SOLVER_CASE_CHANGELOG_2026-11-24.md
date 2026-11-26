# OPHELIE 物理求解器 / Case 变更记录（软件侧 → 物理开发机）

**日期**：2026-11-24（UTC+1 会话）  
**目的**：软件桌面/CLI 侧对 NC 求解器与 case 的改动必须可在**物理问题开发机**上复现合入，避免两套树漂移。  
**本机状态**：求解器增量编译已交回物理机；软件侧 UI/`run.py`/case 已改。请勿假设 3090 上的 `OPHELIE_BUILD` 二进制已含新 CLI。  
**Windows 界面/流程对齐**（非物理核，但读写同一 case）：见 [`OPHELIE_LINUX_TO_WINDOWS_PARITY_HANDOFF_2026-11-24.md`](./OPHELIE_LINUX_TO_WINDOWS_PARITY_HANDOFF_2026-11-24.md)。

---

## 0. 文件与树对照

| 角色 | 路径 |
|---|---|
| 软件 worktree（本会话主仓） | `/home/ubuntu/worktrees/Ophelie-software` |
| 当前桌面实际调用的 build | `OPHELIE_BUILD=/home/ubuntu/SPHinXsys/build` → binary `.../test_3d_ophelie_french_natural_convection_frozen_q` |
| 求解器源（worktree 副本，已打补丁） | `tests/extra_source_and_tests/3d_examples/test_3d_ophelie_french_natural_convection_frozen_q/test_3d_ophelie_french_natural_convection_frozen_q.cpp` |
| 求解器源（SPHinXsys 主树，同样逻辑已打） | `/home/ubuntu/SPHinXsys/tests/.../test_3d_ophelie_french_natural_convection_frozen_q.cpp` |
| 统一 patch 文件 | `docs/ophelie/software/handoff_patches/2026-11-24_nc_thermal_bc_cli.patch`（相对 worktree 源） |
| Case | `docs/ophelie/software/linux_src/examples/natural-convection/case.json` |
| CLI 发射 | `docs/ophelie/software/linux_src/coldcrucible_solver/run.py` |
| GUI（非物理核，但读写 case.thermal） | `docs/ophelie/software/linux_src/desktop/src/MainWindow.cpp` 等 |

**注意**：worktree 与 `/home/ubuntu/SPHinXsys` 里该 cpp **并非逐行相同**（行号有偏移），但本次合入的 **CLI 字段 / 解析 / thermal_bc 应用逻辑相同**。物理机请以**本仓 worktree 的 patch**或下面「精确改动说明」手工合入你们的物理分支。

---

## 1. 求解器 C++ 变更（必须合入物理分支）

### 1.1 新增 CLI 语义

与 Doc232 C（`--doc232-adiabatic-heat`，要求 prescribed-heat、关扩散/浮力）**正交**。桌面用的新模式**保留 EM + thermal diffusion + flow**。

| Flag | 含义 |
|---|---|
| `--thermal-bc=french-natural` | 默认。法国自然对流 Robin+辐射（可再被 `--h-*=` 覆盖） |
| `--thermal-bc=adiabatic`（别名 `adiabatic-walls`） | 关 french natural + 关 Dirichlet；`h_*=0`，`emissivity=0` |
| `--thermal-bc=isothermal-wall`（别名 `isothermal` / `dirichlet-wall`） | `enable_cold_wall_dirichlet=true`；边界粒子钉在 **T0** |
| `--h-side=<W/m2K>` | 仅对 french-natural 有效（设 `thermal_h_side_set`） |
| `--h-bottom=<W/m2K>` | 同上 |
| `--h-free=<W/m2K>` | 同上 |
| `--emissivity=<0..1>` | 同上 |
| `--t-cool=<K>` | 同上；同时写入 `t_cool/t_ambient/t_rad_ambient` |

下划线/连字符均接受：`french_natural` → 内部规范为 `french-natural`。

### 1.2 源码插入点（worktree 行号，约）

1. **Cli 结构体**（`doc232_adiabatic_heat` 旁，~835–860）  
   增加：`thermal_bc_mode`、`thermal_h_*_set`、`thermal_h_*`、`thermal_emissivity*`、`thermal_t_cool*`。

2. **argv 解析**（`--doc232-adiabatic-heat` 之后，~1683–1720）  
   解析上述 flags。

3. **应用 BC**（构造 `OphelieThermalDiffusionOneWayOptions thermal_bc` 且设完默认 h 之后、skull 逻辑之前）  
   - 若 **未** 开 `doc232_adiabatic_heat`：按 `thermal_bc_mode` 改 `enable_french_natural_bc` / `enable_cold_wall_dirichlet` / `h_*` / `emissivity`。  
   - Doc232 C 仍优先（原逻辑不动）。  
   - 打日志：`[ophelie][thermal-bc] mode=...`

完整 diff：见 `handoff_patches/2026-11-24_nc_thermal_bc_cli.patch`。

### 1.3 未改动的求解器行为（仅软件侧配方，供对照）

以下**没有**改 C++，但桌面 EM 路径依赖这些已有 flags（物理机需确认 binary 已支持）：

- `--doc223-paper-flat-slip-top`（无此则 EM 易触发 `U_max_above_0p05_blowup_gate`）
- `--spatial-frozen-q` / `--target-absorbed-power=` / `--em-control=fixed-power`
- `--thermo-em-coupling=periodic` / `--em-update-interval=` / `--enable-thermal-diffusion`
- EM 时 `run.py` **强制** `--hydro-settle-time=max(case, 1.0)`

文献水冷默认仍约：`h_side=300, h_bottom=35, h_free=20, eps=0.8, Tcool=300` → 实测 **P_joule=15 kW** 时 **total_loss≈57 kW**（`loss/P_joule≈3.8`），故整体降温是能量账结果，不是焦耳热未写入。

---

## 2. Case schema 变更

文件：`docs/ophelie/software/linux_src/examples/natural-convection/case.json`

在 `thermal` 对象新增（保留原 `t_initial_k`）：

```json
"thermal": {
  "boundary_mode": "french_natural",
  "h_side_W_m2K": 300,
  "h_bottom_W_m2K": 35,
  "h_free_W_m2K": 20,
  "emissivity": 0.8,
  "t_cool_K": 300,
  "t_initial_k": 1273.2,
  "t_initial_status": "provisional",
  "note": "..."
}
```

| `boundary_mode` | 求解器 |
|---|---|
| `french_natural` | `--thermal-bc=french-natural` + 五个系数 flag |
| `adiabatic` | `--thermal-bc=adiabatic` |
| `isothermal_wall` | `--thermal-bc=isothermal-wall` |

兼容别名（`run.py`）：`water-cooled`/`robin`→french-natural；`cooling_mode` 键亦可读（同义于 `boundary_mode`）。

---

## 3. `run.py` 变更（软件 CLI，物理机若共用需同步）

文件：`docs/ophelie/software/linux_src/coldcrucible_solver/run.py`

1. **`_normalize_thermal_bc_mode` / `_append_thermal_bc_flags`**  
   从 case.thermal 发射 `--thermal-bc=` 与可选 `--h-*=`；写入 `effective-case.json` → `thermal_boundary`。

2. **NC EM（`spatial_frozen_q` / `prescribed_volume_heat` + P>0）**  
   - 使用 Doc242 E1 稳定配方：`--doc223-paper-flat-slip-top`、periodic EM、thermal diffusion、settle≥1 s。  
   - **尊重** `run.output_interval_s`（不再改成 `end_time/4`；此前导致只有约 3 帧且不从首帧起）。  
   - 调用 `_append_thermal_bc_flags`。

3. **帧收集**  
   同时收集 `output/` 与本次运行期间的 `output_backup/`（双 SPHSystem 启动会 rename）。

---

## 4. GUI（仅软件产品；物理机可不编）

- 基本页：**冷却边界** 三选一 + `h_side/h_bottom/h_free/ε/Tcool`（仅 french_natural 可编辑；切换模式自动填预设）。  
- 高级：**「前处理松弛 VTP 间隔（步）【仅前处理】」** — 明确不是结果帧数；结果帧看「后处理帧间隔」（秒）。

---

## 5. 请你在物理开发机执行（编译 / 短跑）

软件侧编译已停下，请你本地完成：

### 5.1 合入求解器

```bash
# 在你们的物理分支上，对 NC frozen_q 源打补丁或手工合入 §1
# patch 路径（软件仓）：
#   docs/ophelie/software/handoff_patches/2026-11-24_nc_thermal_bc_cli.patch
```

若 patch 因上下文偏移失败：按 §1.2 三处手工插入（字段 → parse → apply）。

### 5.2 编译 NC binary

```bash
source /opt/intel/oneapi/setvars.sh --force   # 按你们环境
cmake --build "$OPHELIE_BUILD" --target test_3d_ophelie_french_natural_convection_frozen_q -j"$(nproc)"
```

确认 binary 帮助/试跑接受：

```bash
# 应出现 [ophelie][thermal-bc] mode=adiabatic ...
# （完整 argv 按你们 reload/client-nc 习惯；以下为关键增量）
.../test_3d_ophelie_french_natural_convection_frozen_q \
  --client-nc-geometry --client-nc-material \
  --doc223-paper-flat-slip-top \
  --spatial-frozen-q --em-control=fixed-power --target-absorbed-power=15000 \
  --thermo-em-coupling=periodic --em-update-interval=0.1 --aind=off \
  --enable-thermal-diffusion \
  --thermal-bc=adiabatic \
  --end-time=0.2 --hydro-settle-time=1.0 --state-record-interval=0.05 \
  --reload-dir=... --summary-json=...
```

### 5.3 验收期望

| 检查 | 期望 |
|---|---|
| 日志 | `[ophelie][thermal-bc] mode=adiabatic` |
| `P_joule_W` | ≈ 15000 |
| `total_heat_loss` / side loss | ≈ 0（或较 french-natural 低几个数量级） |
| `T_mean` | 短窗内相对初值应**上升或至少不按 15 vs 57 kW 那样单调猛降** |
| french-natural 对照 | `--thermal-bc=french-natural --h-side=300 ...` 仍可净降温 |

### 5.4 软件机（可选，你编完 binary 后）

```bash
# 桌面 GUI（若需新冷却控件）
cmake --build docs/ophelie/software/linux_src/desktop/build -j"$(nproc)"
# 指向含新 CLI 的 OPHELIE_BUILD 后再 launch_desktop.sh
```

---

## 6. 本轮相关但非本次 C++ 的既有问题（备忘）

| 现象 | 原因 | 处置 |
|---|---|---|
| EM 只跑出约 3 帧、不像从第 1 帧 | 曾把 `state-record-interval` 粗化为 `end_time/4` | **已在 run.py 撤销**；帧间隔=case `output_interval_s` |
| 高级填 20 以为 20 帧 | `relax_vtp_every` 只服务前处理松弛 | UI 已标【仅前处理】；结果帧用「后处理帧间隔」秒 |
| 有焦耳热但整体降温 | french-natural 散热 ≫ 15 kW | 用 `--thermal-bc=adiabatic` 或加大吸收功率 / 降 h_side |

---

## 7. 回传请求

物理机合入并编译通过后，请回传：

1. 合入的物理分支名 + commit SHA  
2. 一段含 `[ophelie][thermal-bc]` 的 solver.log（adiabatic + 可选 french-natural）  
3. 若 patch 有冲突：冲突文件与你们最终采用的片段  

之后软件仓只跟该 SHA 的 binary/能力声明对齐，避免再改「影子求解器」。
