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
