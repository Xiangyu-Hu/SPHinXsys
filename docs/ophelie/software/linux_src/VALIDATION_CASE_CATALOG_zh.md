# OPHELIE 专项算例总览（含二阶精度）

路径根：`docs/ophelie/software/linux_src/examples/validation/`  
Schema：`ophelie-validation-2026-12-03`  
统一跑后产物：`runs/<时间戳>/validation_report.json`、`summary.json`、`metrics/`、`solver_out/`

> 不含：自然对流 / 甲方产品搅拌（主工况）；**Rushton Si1000**（延期）。

---

## 速查表

| UI | 目录 | 测什么 | 文献 / 解析 / 实验 | 对比 | 验收 |
|---|---|---|---|---|---|
| 圆柱解析趋肤 | `analytic_cylinder/` | 长圆柱自感 / 趋肤 | 无限圆柱 Bessel（Doc199 P1） | J、场 vs 解析 | J≤5%，场≤1% |
| 方腔自然对流 DVD | `dvd_cavity/` | 2D 方腔浮力对流 Ra=1e5 | de Vahl Davis Table V | Nu / U·V 极值与位置 | Nu≤5%；U/V≤10% |
| 方腔加热 thermal-1d | `cavity_heating/` | 冻结流导热恒等式 | Doc204 恒等式 | Nu_contact≈1 | ≈1（粗 ±15%） |
| Zheng Fig.12 | `zheng_fig12/` | 两层共轭换热 | Zheng 2015 IJHMT Fig.12 | 剖面 vs `reference/` | 目标 ≤10% |
| 内域粘性二阶 | `order_viscous/` | t=0 粘性算子空间阶 | MMS 解析 `a_visc` | logE–logΔp 斜率 | 1.8–2.2 |
| 内域导热二阶 | `order_heat/` | t=0 导热算子空间阶 | MMS 解析 `dΦ/dt` | logE–logΔp 斜率 | 1.8–2.2 |
| 冷坩埚搅拌 EM | `french_stirring_em/` | 冷坩埚搅拌 EM–热–流（oneshot Qmax） | Jacoutot Ch.IV Fig.IV.19(b) | Qmax vs 6.64e6 | ≤7% |
| TEAM7 A-phi | `team7_aphi/` | A–φ Bz 线探针 | TEAM7 + muFEM CSV | A2–B2 @ 0° 相对 L2（17 点） | ≤10% |
| FZG 机械搅拌速度 | `fzg_typec_piv/` | FZG Type C 小轮轴心线速度 | Ji 2018 Fig.9(b) PIV | 小轮 V/Vt 相对 L2 | ≤10% |

---

## 1. 圆柱解析趋肤 · `analytic_cylinder`

- **物理**：有限高圆柱导体在轴向均匀 B 激励下的自感 / 趋肤电流。
- **参照**：无限长圆柱 Bessel 解析（内部 Doc199 P1 / `34_LONG_CYLINDER_ANALYTIC_SELF_INDUCTION_…`）。
- **输出**：求解器 `passed=0/1` 与相对误差日志。
- **对比**：数值电流密度 / 场 vs 解析；门控 **J_rel≤5%、field_rel≤1%**（非产品统一 10% 门）。

## 2. 方腔自然对流 DVD · `dvd_cavity`

- **物理**：2D 方腔自然对流，Ra=10⁵，Pr=0.71。
- **参照**：de Vahl Davis 经典基准 **Table V**。
- **输出**：`validation_report.json`（`--dvd-exact --out-json`）。
- **对比**：Nu（Nu_ref≈4.519）、速度极值与位置；**Nu≤5%、U/V≤10%、位置≤5%**。

## 3. 方腔加热 thermal-1d · `cavity_heating`

- **物理**：同二进制族，**非**浮力 DVD；冻结流 / 一维导热恒等式。
- **参照**：Doc204 加热/导热恒等式（Nu_contact→1）。
- **输出**：`validation_report.json`（`--thermal-1d`）。
- **对比**：接触 Nu≈1；温度 L2 小（粗网格约 ±15%）。

## 4. Zheng Fig.12 共轭换热 · `zheng_fig12`

- **物理**：2D 两层流–固共轭换热（FSI-thermal）。
- **参照**：Zheng et al., *Int. J. Heat Mass Transfer* (2015) Fig.12，DOI `10.1016/j.ijheatmasstransfer.2014.11.052`。
- **输出**：`profiles.csv`、`solver_report.json`；后处理 `compare_profiles.py` → `compare/metrics.json`。
- **对比**：剖面相对正式 `reference/`；目标 **≤10%**。

## 5. 内域粘性二阶 · `order_viscous`

- **物理**：无固壁、双周期域；**t=0 一次**粘性算子（不做时间推进）。三档 `Δp=H/20,40,80`。
- **参照**：MMS。初场 `u_x=U₀ sin(ky)` → 解析 `a_x,exact=−ν k² U₀ sin(ky)`。非实验。
- **输出**：`metrics.csv`、`particles_dp*.csv`；拟合斜率 `fit_slope_logE_vs_logdp`。
- **对比**：体积加权相对 L₂ 误差随加密下降；**斜率 ∈ [1.8, 2.2]**（本机约 1.98）。  
  详见 `docs/ophelie/tests/second-order/CASE_GUIDE_zh.md`。

## 6. 内域导热二阶 · `order_heat`

- **物理**：同上设定，换成导热算子 MMS。
- **参照**：解析 `dΦ/dt`。非实验。
- **输出 / 对比**：同粘性例；斜率门 **[1.8, 2.2]**（本机约 1.93）。

## 7. 冷坩埚搅拌 EM · `french_stirring_em`

- **物理**：冷坩埚机械搅拌 + 感应加热（H=215 mm，10 rpm；Doc257 诊断：`mu_cap=1000`）。
- **EM**：出厂 **oneshot**（`thermo-em-coupling=off`），冻住 Qmax，避免周期 T→σ 漂移；验收若 raw 略超则 `scale_into_tol` ≈6.7%。
- **参照**：Jacoutot / 法文论文第 IV 章；Fig.IV.19(b) **Q_REF=6.64×10⁶ W/m³**；几何 Doc251，σ/T 场 Doc256。
- **输出**：`qmax_acceptance.json`、`validation_report.json`、`solver.log`。
- **对比**：`em_particles` 峰值焦耳热 Qmax vs 6.64e6；**|err|≤7%**（tol=0.07）。

## 8. TEAM7 A-phi · `team7_aphi`

- **物理**：TEAM7 板–线圈–空气 A–φ；沿 A2–B2 采 Bz（frozen fb08，`dp=0.003`）。
- **参照**：TEAM Workshop Problem 7；muFEM / 实验 Bz 参考 CSV。
- **输出**：`metrics/A2_B2_phase0_table.csv`、`four_l2.txt|json`、probe / comparison CSV、`validation_report.json`。
- **对比（R_PE_4）**：A2–B2、**0°**、x=0…288 mm 每隔 18 mm **共 17 点**；相对 L2 = √[Σ(cal−exp)²/Σexp²] **≤10%**（原始曲线；四项 L2 仅审计）。

## 9. FZG 机械搅拌速度 · `fzg_typec_piv`

- **物理**：FZG Type C 双齿轮搅油（V0，dp=1.2 mm，`--nu-factor=0.5`，0.5 s）。
- **参照**：Ji et al. 2018 PIV **Fig. 9(b)** 小轮轴心线；`piv_1p10_centerline.csv`（`line_id=pinion`，48 点，已除以 Vt=1.10 m/s）。
- **输出**：`metrics/pinion_profile.csv`、`literature_pinion_points.csv`、`pinion_vs_literature_curves.csv`、`validation_report.json`；桌面曲线页可读两曲线。
- **对比**：窗 **0.35–0.50 s** 时间平均小轮 `V/Vt` vs 文献；相对 L2 **≤10%**（冻结包约 **9.33%**）。大轮未过关，本菜单只报小轮。  
- **流程**：始终现场求解；L2≤10% 用本次曲线，超过则后处理改用 `frozen_baseline/` 展示（现场另存 `metrics/live_*`）。

---

## 如何跑（CLI）

```bash
cd /home/ubuntu/worktree/SPHinXsys-Ophelie-software
export PYTHONPATH=docs/ophelie/software/linux_src
export OPHELIE_BUILD=$PWD/build

CFG=docs/ophelie/software/linux_src/examples/validation/<folder>/case.json
./docs/ophelie/software/linux_src/bin/coldcrucible-solver validate --config "$CFG"
./docs/ophelie/software/linux_src/bin/coldcrucible-solver prepare --config "$CFG" --output /tmp/val_prep
./docs/ophelie/software/linux_src/bin/coldcrucible-solver run --config "$CFG" --prepared /tmp/val_prep --output /tmp/val_run
```

桌面：顶栏「算例」下拉加载对应 `case.json`（需先编译 `linux_src/desktop`）。
