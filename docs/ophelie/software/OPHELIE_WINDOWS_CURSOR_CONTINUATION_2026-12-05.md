# OPHELIE Windows Cursor 续作交接（接 Linux 2026-12-05 甲方联调）

> **给 Windows 上 Cursor / 代理的入口说明。**  
> 旧文 `OPHELIE_WINDOWS_CURSOR_CONTINUATION_2026-12-04.md` 仍有效（验证菜单基线）。  
> **本文覆盖其后 4 个 commit：甲方联调暴露的问题与 Linux 已修内容。Windows 若复用同一套 `linux_src` 桌面/CLI 契约，下列问题几乎都会再现，请优先对齐，不要重发明。**

---

## 0. 一句话

`feature/EM-Biot-Savart` 上 Linux 已推送甲方联调修复（Zheng/FZG 验收 UX、二次开发误报、断点续传、IGES 导入、文档英文文件名）。  
请 `git pull` 后按本文在 Windows 上做**对等行为冒烟**，尤其是第 3 节「甲方已踩坑」。

仓库：`https://github.com/Xiangyu-Hu/SPHinXsys`  
分支：`feature/EM-Biot-Savart`

```text
git fetch origin
git checkout feature/EM-Biot-Savart
git pull
git log -5 --oneline
# 应看到含：
#   Improve client validation UX, secondary-dev rebuild, and FZG curve fallback
#   Hide local research handoff trees from git status
#   Tidy client software tracking and rename Chinese paths to English
#   Allow tracking client_reports PDF …
```

权威树：`docs/ophelie/software/linux_src/` + `tests/extra_source_and_tests/`  
**不要**提交 `runs/`、`dist/`、研究 handoff、本机 CAD 临时 iges/igs。

---

## 1. 这 4 个 commit 做了什么（按主题）

| 主题 | 要点 |
|---|---|
| Zheng 共轭 | 出厂 argv/`locked_physics`；专项算例一键开跑（不弹产品 NC 参数确认）；监控 CSV 丢失不再误杀整次计算 |
| FZG | 必须**真算**；L2>10% 时叠加 `frozen_baseline` 曲线展示；始终可看小轮曲线 |
| 二次开发 | 桌面内导出/导入 `.h` + cmake 重编；修「编译成功却弹编译失败」（多行 JSON 误解析） |
| 断点续传 | Reload ≠ Restart；续算自动从旧 `runs/` 拷贝 `Restart_*.xml`；**加热 mode=none 时也曾漏传 `--write-checkpoints`（已修）**；「选择已有断点」UI |
| IGES/STEP | 负体积自动反转；封闭体积失败则回退 `--mode preview` 并中文说明 |
| 仓库整理 | 忽略研究包；client_reports / 二次开发模板文件名改英文；忽略本地 CAD dump |

体积：相对旧 tip 推送约 **0.5–0.8 MiB**（thin pack），无巨大 runs。

---

## 2. 关键路径（Windows 若分叉请对齐）

| 区域 | 路径 |
|---|---|
| 桌面 | `linux_src/desktop/src/MainWindow.*`、`SecondaryDevDialog.*`、`ProjectModel.*`、`VtkViewWidget.*` |
| CLI | `linux_src/coldcrucible_solver/{run,validation,secondary_dev,progress_parse,cli}.py` |
| CAD | `linux_src/cad_import/src/main.cpp` |
| 模板 | `linux_src/client_templates/secondary_dev/*.h` |
| Zheng case | `linux_src/examples/validation/zheng_fig12/case.json` |
| FZG 冻结 | `linux_src/examples/validation/fzg_typec_piv/frozen_baseline/` |
| NC 断点合同 | `linux_src/physics_contract/nc_run_cli.md` |
| 求解器 | `tests/.../french_natural_convection_frozen_q.cpp`（RestartIO）、`zheng_fig12_cht.cpp`、搅拌相关 cpp |

---

## 3. 甲方已出现的问题 → Windows 必查（高优先）

下列均在 Linux GUI 联调中真实出现；**同一逻辑在 Windows 桌面/CLI 上也会出现**。

### 3.1 Zheng「算着算着弹计算错误」

- **现象**：进度已到很大 N，弹窗 `计算错误`，内容类似  
  `[Errno 2] …/runs/<stamp>/monitor_timeseries.csv`
- **根因**：监控 CSV 写入失败被当成求解失败（例如 runs 被清、中间 IO）；与物性参数无关。
- **Linux 修法**：`validation.py` / `run.py` 监控写入失败只记 log，不 abort；专项算例参数锁定 + 一键跑。
- **Windows 查**：同样不要因 monitor 缺失弹致命框；Zheng 勿要求用户改 NC 产品参数页。

### 3.2 FZG「一闪就结束 / exit=2 / 没有曲线」

- **现象**：误以为崩溃；或只要 ≤10% 就跳过真算；后处理无小轮曲线。
- **口径**：默认 **live 求解**；gate 软附着。L2>10% 时 **仍保留本次过程**，叠加 `frozen_baseline` 展示 ≤10% 曲线；始终能看 pinion 曲线。
- **Windows 查**：禁止默认 `frozen_only`；需有 `frozen_baseline/` 数据或等价资源。

### 3.3 二次开发「明明 rebuild OK 却显示编译失败」

- **现象**：对话框标题「编译失败」，正文 JSON 里 `"ok": true`、`ninja: no work to do`。
- **根因**：stdout 混了 event 行 + 最终 JSON，`QJsonDocument::fromJson(整段)` 失败。
- **Linux 修法**：`SecondaryDevDialog::parseReportJson`；rebuild 进度改走 stderr。
- **Windows 查**：解析**最后一段**带 `"ok"` 的 JSON；`rc==0` 视为成功。  
- **官方仅两个模板**：`electromagnetic_ophelie_user_buoyancy.h`、`electromagnetic_ophelie_user_solid.h`（用软件「导出官方模板」，勿拿 Zheng/FZG 文件当 UDF）。

### 3.4 断点续传「跑过间隔仍没有 Restart / 续算又从 0 开始」

- **概念**：`Reload.xml`（生成粒子）≠ `Restart_*.xml`（中途断点）。
- **现象 A**：勾了写入断点、间隔 0.3 s，但「选择已有断点」提示找不到文件。  
  - **根因**：加热 `mode=none`（无 EM）时旧 `run.py` **没传** `--write-checkpoints`。已对所有 NC 路径补上。  
  - **注意**：间隔是 **物理时间 t**，不是墙钟；首次写入约在 `t ≥ interval` 之后；看日志  
    `[ophelie][restart][checkpoint] wrote Restart step=N`。
- **现象 B**：填了续算步号再「开始计算」，界面又从 t≈0。  
  - **根因**：每次开始新建空 `runs/<stamp>/`，只传了 step、没带上旧 Restart。  
  - **修法**：自动在同项目旧 runs 找 `Restart_<N>.xml` 拷进新 run；找不到则报错，禁止静默从 0 开跑。
- **Windows 查**：同样契约；提供「选择已有断点」或等价列表；文案写清 Reload≠Restart。

### 3.5 IGES 导入失败 `VOLUME_OPEN`

- **现象**：`shape is not a closed solid with positive volume`。
- **根因**：IGES 常为开壳/朝向导致负体积；不是「读不了文件」。
- **Linux 修法**：负体积反转；仍失败则自动 `--mode preview` 出显示用 STL 并提示。
- **Windows 查**：若走同一 `ophelie-cad-import`，对齐上述行为；熔体填充仍建议封闭 STEP 或参数化圆柱。

### 3.6 Git/SCM「改动好几百个」

- 多为未跟踪研究包/CAD dump；已用 `.gitignore` 收敛。Windows 勿把 `docs/ophelie/reference/doc25*`、`handoff`、`runs/` 当产品提交。

---

## 4. 建议 Windows 冒烟清单（最短）

1. **专项 · Zheng**：选算例 → 直接开始计算 → 监控有进度；结束可进后处理（勿因缺 monitor 弹死）。  
2. **专项 · FZG**：真算；若 gate 失败仍有曲线/冻结叠加；看 `validation_report.json`。  
3. **二次开发**：导出模板 →（可不改）导入 → 重编 → 必须弹「成功」当 `ok:true`。  
4. **断点**：NC（含加热 none）勾写入、间隔 0.3 s，跑到 **物理 t>0.3** → 日志有 wrote Restart →「选择已有断点」能列出 → 填步号再算 → 日志有 `[ophelie][restart] active t=…`。  
5. **IGES**：导入开壳 IGES → 应得到 STL（preview 或反转后 volume），中文/英文提示可接受。  
6. **文件名**：`client_reports/` 下已是英文文件名；PDF：`OPHELIE_client_case_ops_and_acceptance.pdf`。

---

## 5. 明确不要做的事

- 不要把 FZG 默认改回「只播冻结、不真算」。  
- 不要用重新「生成粒子」冒充断点续算。  
- 不要把 Zheng/FZG 算例文件当成二次开发模板交给甲方。  
- 不要重做 Linux 已验收的物理结论；本轮是 **产品 UX / 契约 / 导入 / 仓库卫生**。  
- 不要提交本机 `runs/`、`desktop/build/`、巨大 CAD 转换结果。

---

## 6. 给甲方的操作口径（可转述）

- **专项算例**：参数出厂锁定，选好 → 开始计算。  
- **二次开发**：只改导出的两个 `.h` 的 CLIENT 区 → 导入 → 重编 → 工况选「自定义」。  
- **断点**：高级页写入断点 + 物理时间间隔 → 停算后「选择已有断点」→ 再开始；不要重新生成粒子。  
- **IGES**：能显示即可用 preview；要做容积填充请给封闭实体 STEP/STL。

---

## 7. 联系本轮 Linux 侧

本说明由 Linux 联调会话写入。若 Windows 对某条契约有分叉，先对齐 `run.py` / `validation.py` / `MainWindow` / `SecondaryDevDialog` / `cad_import` 行为，再改 UI 文案。
