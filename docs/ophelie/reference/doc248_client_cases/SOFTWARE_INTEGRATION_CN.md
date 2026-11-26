# 软件机：纳入本次推送（甲方 NC + 甲方搅拌）

**分支 / 提交**：`feature/EM-Biot-Savart` @ `d26f59e94`（或之后包含该合入的 tip）  
**口径**：工程 ASSUMED；界面勿标文献 PASS  
**原则**：两个甲方 case 均默认从**温度场初场**起步；运行中**周期更新电磁**，再按**目标焦耳热（吸收功率）**做形状/功率修复。搅拌默认**刚体桨**，弹性桨为可选项。

---

## 0. 软件机先拉代码

```bash
cd <软件机 SPHInXsys 根目录>
git fetch origin
git checkout feature/EM-Biot-Savart
git pull --ff-only origin feature/EM-Biot-Savart
# 应能看到 d26f59e94 或其后 tip
git log -1 --oneline
```

编译（按本机 `BUILD` 改路径）：

```bash
bash docs/ophelie/reference/doc248_client_cases/COMPILE.sh
# 至少需要：
#   test_3d_ophelie_client_nc_glass_relax
#   test_3d_ophelie_french_natural_convection_frozen_q
#   test_3d_ophelie_client_stirring_glass_relax
#   test_3d_ophelie_client_stirring_rigid_heated   # 默认搅拌
#   test_3d_ophelie_client_stirring_f1_heated_elastic  # 可选弹性
```

粒子（H=230 mm，须本机 relax，勿用旧 180 mm Reload）：

```bash
bash docs/ophelie/reference/doc248_client_cases/01_generate_particles.sh
```

---

## 1. 软件产品里挂哪两个 case

| UI 名称（建议） | 身份 | 默认求解器 | 配置真源 |
|----------------|------|------------|----------|
| **甲方自然对流** | Doc248 C0 | `frozen_q` + `--client-nc-*` | `configs/C0_effective.json` |
| **甲方搅拌** | Doc248 C2r（默认刚体） | `client_stirring_rigid_heated` | `configs/C2r_rigid_effective.json` |
| 甲方搅拌 · 弹性（高级/可选） | Doc248 C2 | `client_stirring_f1_heated_elastic` | `configs/C2_effective.json` |

几何 / 探针：`configs/geometry_and_probe_mapping.json`（R=0.1415 m，H=0.230 m）。

---

## 2. 共同产品语义（两 case 都要遵守）

### 2.1 从温度分布初场开始（默认开）

| Case | 默认初场 CSV | CLI |
|------|--------------|-----|
| 甲方 NC | `docs/ophelie/reference/doc248_client_cases/configs/client_nc_gpt_H230_T_rz.csv` | `--init-T-rz-csv=` |
| 甲方搅拌 | `docs/ophelie/reference/standard_data/doc248_seeds/SEED_CLIENT_STIR_Fig8a_T_rz.csv` | `--init-T-rz-csv=` |

- 列：`r_m,z_m,T_K`（规则 rz 网格）。  
- UI：**「温度初场」默认指向上表**；允许用户换 CSV，但出厂默认不要等温 T0。  
- `t_initial_k`（约 1273.15 K）仍作参考温 / ΔT 锚，**不要**再当成「整池等温启动」的产品默认。

### 2.2 周期更新电磁 + 目标焦耳热修复

产品叙事统一写成：

1. 周期求解 / 刷新电磁场（`thermo-em-coupling=periodic`，默认间隔 **0.5 s**）；  
2. 得到熔体焦耳热分布后，按**目标吸收功率**做归一 / 修复（fixed-power / target-absorbed）；  
3. （可选）用工程 Q 形状杠杆把功率分布往文献舌形靠，再重新归一到同一目标功率。

| Case | 目标吸收功率（默认） | 电源账本 | 形状修复（默认） |
|------|---------------------|----------|------------------|
| 甲方 NC | **18 kW** | 发电机 30 kW（工程 ASSUMED） | `--doc246-q-upper-kappa=3.5` + coil 带 `0.68–0.97 H` |
| 甲方搅拌 | **15 kW**（与现网 ASSUMED 体热源同量级；可调） | 发电机 30 kW | `--init-Q-rz-csv=` Fig.10 映射形状；功率按目标归一 |

说明：

- NC 走完整 EM：`frozen_q --em-control=fixed-power --target-absorbed-power=18000`。  
- 搅拌刚体/弹性二进制当前脚本是 **`--heat-power=` 体热源 + Q 形状 CSV**（工程演示）。软件层请仍按「目标焦耳热」展示：UI 目标功率 ↔ `heat-power` / 未来 EM `target-absorbed-power`；**Q CSV 只定形状，不定总功率**。  
- 若软件后续接到 `french_stirring_em --client-stir-*` 真 EM，则改为与法国搅拌相同的 `--fig10-q-correct` + `--target-absorbed-power=`；**初场 / 刚体默认 / 目标功率语义不变**。

---

## 3. 甲方自然对流 — 出厂默认（写入软件）

对应脚本：`02_run_C0_nc.sh`（已与短烟锁定一致）。

| 项 | 默认值 |
|----|--------|
| 几何 | `--client-nc-geometry --client-nc-material`，dp=0.010，**H=0.230** |
| 顶面 | `--doc223-paper-flat-slip-top` |
| 温度初场 | GPT：`client_nc_gpt_H230_T_rz.csv` |
| EM | `fixed-power`，**target=18000 W**，`em-update-interval=0.5`，`aind=off` |
| Q 形状修复 | `Q_UPPER_KAPPA=3.5`；`COIL_Z_FRAC_LO=0.68`；`COIL_Z_FRAC_HI=0.97` |
| 冷却（Robin） | h_side=70，h_bottom=35，h_free=10，emissivity=0.4，T_cool=300 K |
| 结束时间（UI 短烟） | 10–60 s；长跑可再开 |

一键核对：

```bash
# 默认即标准口径（无需再手填 INIT_T_RZ）
END_TIME=10 bash docs/ophelie/reference/doc248_client_cases/02_run_C0_nc.sh
```

---

## 4. 甲方搅拌 — 出厂默认刚体，弹性为可选项

### 4.1 默认：刚体（C2r）

| 项 | 默认值 |
|----|--------|
| 求解器 | `test_3d_ophelie_client_stirring_rigid_heated` |
| 机构 | **规定刚体转动**（无 NeoHookean 子步） |
| 转速 | 10 rpm；`omega_ramp≈0.5 s` |
| 温度初场 | `SEED_CLIENT_STIR_Fig8a_T_rz.csv` |
| Q 形状 | `SEED_CLIENT_STIR_Fig10_Q_rz.csv`（映射到甲方 R/H） |
| 目标热功率 | **15000 W**（`--heat-power=`；按目标焦耳热理解） |
| 长跑 | end≈7200 s；可 `--target-T-K=1400` 提前停 |
| 粒子 | stir Reload，`dp=0.005`，H=0.230 |

```bash
bash docs/ophelie/reference/doc248_client_cases/04_run_C2r_rigid_stir.sh
```

**软件 UI**：主按钮「甲方搅拌」→ 只启动刚体路径；不要默认进弹性。

### 4.2 可选项：弹性（C2）

| 项 | 建议默认（选项开启时） |
|----|------------------------|
| 求解器 | `test_3d_ophelie_client_stirring_f1_heated_elastic` |
| E | **2e8 Pa（ASSUMED soft）**；不锈钢 2e11 仅短烟且易 ~0.3 s 跑飞 |
| 初场 | 与刚体相同 Fig8a T + Fig10 Q |
| 热功率 | 15000 W |
| 短窗 | end≈5 s（数值稳跑）；长升温仍回刚体 |

```bash
END_TIME=5 bash docs/ophelie/reference/doc248_client_cases/03_run_C2_stir.sh
```

界面文案建议：弹性 =「FSI / 应力应变观察（软 E，非不锈钢证书）」；冲温 / 生产长跑 = 刚体。

---

## 5. 软件配置对象（建议直接读 JSON）

出厂 profile 建议内嵌或运行时加载：

1. `docs/ophelie/reference/doc248_client_cases/configs/C0_effective.json` → 甲方 NC  
2. `docs/ophelie/reference/doc248_client_cases/configs/C2r_rigid_effective.json` → 甲方搅拌（默认）  
3. `docs/ophelie/reference/doc248_client_cases/configs/C2_effective.json` → 搅拌·弹性（可选）  
4. `docs/ophelie/reference/doc248_client_cases/configs/geometry_and_probe_mapping.json` → 探针 / 几何

种子路径（相对仓库根）：

```text
# NC 温度初场
docs/ophelie/reference/doc248_client_cases/configs/client_nc_gpt_H230_T_rz.csv

# 搅拌温度 + Q 形状
docs/ophelie/reference/standard_data/doc248_seeds/SEED_CLIENT_STIR_Fig8a_T_rz.csv
docs/ophelie/reference/standard_data/doc248_seeds/SEED_CLIENT_STIR_Fig10_Q_rz.csv
```

> 大 zip / 预览 PNG 可能未进 git（本机 gitignore）；**标准 CSV 已在仓库**。若缺 GPT CSV，从算例机拷  
> `configs/client_nc_gpt_H230_T_rz.csv`。

---

## 6. UI 开关清单（最少集）

**甲方 NC**

- [x] 温度初场 CSV（默认 GPT H230）  
- [x] 目标吸收功率（默认 18 kW）  
- [x] EM 刷新间隔（默认 0.5 s）  
- [x] Q 上偏 κ（默认 3.5）  
- [x] 线圈高度分数 lo/hi（默认 0.68 / 0.97）  
- [ ] 等温启动（高级；非默认）

**甲方搅拌**

- [x] 桨模式：**刚体（默认）** / 弹性（可选）  
- [x] 温度初场 CSV（默认 Fig8a 映射）  
- [x] Q 形状 CSV（默认 Fig10 映射）  
- [x] 目标热功率（默认 15 kW）  
- [x] 转速 / 斜坡  
- [ ] 弹性 E（仅弹性模式显示；默认 soft 2e8）

---

## 7. 验收口令（软件机自测）

```bash
# 1) NC 短烟：应加载 GPT IC + 18 kW，exit=0
END_TIME=10 bash docs/ophelie/reference/doc248_client_cases/02_run_C0_nc.sh

# 2) 搅拌默认刚体：应打印 ASSUMED IC T/Q，刚体二进制
END_TIME=10 MAX_WALL_HOURS=1 bash docs/ophelie/reference/doc248_client_cases/04_run_C2r_rigid_stir.sh

# 3) 弹性可选项（勿当默认）
END_TIME=2 bash docs/ophelie/reference/doc248_client_cases/03_run_C2_stir.sh
```

日志里应能看到：`init-T-rz-csv=...`、目标功率 / heat-power、（NC）`fixed-power` 与 κ/coil。  
中面温度应保持分层热舌，而不是整池等温。

---

## 8. 给实现的一句话

> 拉 `d26f59e94` 后：软件默认挂 **甲方 NC（GPT 温场初场 + 周期 EM + 18 kW 目标焦耳热修复）** 与 **甲方搅拌刚体（Fig8a 温场 + Fig10 Q 形状 + 15 kW 目标热）**；弹性搅拌仅作高级选项。不要默认等温启动，不要默认弹性桨。
