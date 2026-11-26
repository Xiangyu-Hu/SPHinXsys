# 静水沉降物理退出（软件适配）

上游实现：物理仓 Doc245（`frozen_q` binary）。  
软件侧 **不复制** C++ 算法，只通过 case / `run.py` 透传 CLI，并解析日志。

## 问题

仅按 `--hydro-settle-time` 跑满时，声学 `dt` 塌缩会导致墙钟极长，GUI 像「沉降算不停」。

## 判据（binary 默认）

| 判据 | CLI | case 字段 | 默认 | 作用 |
|------|-----|-----------|------|------|
| 最大物理时间 | `--hydro-settle-time=` | `run.hydro_settle_s` | 0.05（客户端示例） | 上限 |
| 速度安静 | `--hydro-settle-u-quiet=` | `run.hydro_settle_u_quiet` | **5e-3** | `U_max` 低于阈值 |
| 连续安静步 | `--hydro-settle-quiet-steps=` | `run.hydro_settle_quiet_steps` | 20 | 连续 advection 步 |
| 最短沉降 | `--hydro-settle-min-time=` | `run.hydro_settle_min_time` | 0.01 | 避免第一步误触发 |
| 最大推进步 | `--hydro-settle-max-adv-steps=` | `run.hydro_settle_max_adv_steps` | 1e5 | 防无限小 dt |
| dt 塌缩 | `--hydro-settle-dt-floor=` / collapse steps | 可选 | auto / 50 | 提前结束 WARNING |

结束后 binary 仍 **清零速度** 再进正式计算。

关闭安静判据、恢复纯时间：`hydro_settle_u_quiet: 0` → `--hydro-settle-u-quiet=0`。

## 日志关键字（`run.py` / GUI）

- `[ophelie][doc245][settle] criteria:` → 沉降开始，phase=`settle`
- `[ophelie][stage4.1] hydro settle:` → 心跳（含 `U_max` / `quiet_streak`）
- `[ophelie][doc245][settle] U_quiet reached` / `WARNING acoustic_dt collapsed` / `max_adv_steps`
- `[ophelie][stage4.1] hydro settle done: reason=` → `u_quiet|dt_ac_collapse|max_adv_steps|max_time`

## Binary 来源

物理 Doc245 未合入本分支前：

```bash
export OPHELIE_BUILD=$HOME/SPHinXsys/build
# 或
export OPHELIE_BIN_NC_RUN=$HOME/SPHinXsys/build/tests/extra_source_and_tests/3d_examples/test_3d_ophelie_french_natural_convection_frozen_q/bin/test_3d_ophelie_french_natural_convection_frozen_q
```
