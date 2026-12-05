# nc_run CLI 契约（软件依赖）

Binary：`test_3d_ophelie_french_natural_convection_frozen_q`  
解析：`coldcrucible_solver.paths.resolve_binary("nc_run")`

## 客户端始终传入（NC）

- `--client-nc-geometry` / `--client-nc-material`
- `--dp=` / `--melt-height=` / `--reload-dir=` / `--summary-json=`
- `--end-time=` / `--state-record-interval=`
- `--hydro-settle-time=`（最大沉降物理时间）

## 电磁加热路径额外

- `--doc223-paper-flat-slip-top` / `--spatial-frozen-q`
- `--em-control=fixed-power` / `--target-absorbed-power=`
- `--thermo-em-coupling=periodic` / `--em-update-interval=` / `--aind=`
- `--enable-thermal-diffusion` / 可选 `--coil-current=`
- `--doc224-u-blowup-gate=`（客户端长演示默认 `50` m/s；lit 默认绝对 `0.05`）
  - case：`run.u_blowup_gate_mps`
- `--buoyancy-model=boussinesq|none|custom`（二次开发槽；case：`material.buoyancy_model`）
- 热边界 flags（见 `run.py` `_append_thermal_bc_flags`）

## Doc245 沉降物理退出（软件透传）

| CLI | case 字段 |
|-----|-----------|
| `--hydro-settle-u-quiet=` | `run.hydro_settle_u_quiet` |
| `--hydro-settle-quiet-steps=` | `run.hydro_settle_quiet_steps` |
| `--hydro-settle-min-time=` | `run.hydro_settle_min_time` |
| `--hydro-settle-max-adv-steps=` | `run.hydro_settle_max_adv_steps`（可选） |
| `--hydro-settle-dt-floor=` | `run.hydro_settle_dt_floor`（可选，`<=0` = auto） |
| `--hydro-settle-dt-collapse-steps=` | `run.hydro_settle_dt_collapse_steps`（可选） |

旧 binary 若不识别这些 flag，求解器会报未知参数；联调请用已含 Doc245 的物理 build。

## 断点续传（RestartIO；≠ Reload）

| CLI | 含义 |
|-----|------|
| `--write-checkpoints` | 开启中途写 `Restart_<adv>.xml` |
| `--checkpoint-interval=<s>` | 按物理时间写盘（>0 时自动开启 write） |
| `--restart-step=<adv>` | 从该 advection 步续算（并跳过 hydro settle / 重灌初场 T） |
| `--restart-dir=` | 默认 `<summary parent\|./output>/restart`；旁路 `sidecars/client_nc_state*.json`（EM 调度/ledger） |

`Reload.xml` 仍只负责松弛后初粒子；续算必须成对提供 `Restart_*.xml` + sidecar。

### 桌面 / `run.py` 操作口径

1. **写断点**：`case.json` → `run.write_checkpoints=true`、`run.checkpoint_interval_s`（GUI「高级」）。文件落在**当次** `runs/<时间戳>/restart/`（NC）或 `…/solver_out/restart/`（刚体搅拌）。  
2. **续算**：把 `run.restart_step` 设为日志 `wrote Restart step=N` 的 N，再「开始计算」。  
3. 每次「开始计算」都会新建空的 `runs/<新时间戳>/`。`run.py` 会在同项目更早的 `runs/` 里查找 `Restart_<N>.xml`，**拷贝进新 run 的 restart/**，并传 `--restart-step` / `--restart-dir`。找不到则报错退出，避免静默从 t=0 开跑。  
4. 不要用「重新生成粒子 / 导入 Reload」当续算；那只会重置初场。
