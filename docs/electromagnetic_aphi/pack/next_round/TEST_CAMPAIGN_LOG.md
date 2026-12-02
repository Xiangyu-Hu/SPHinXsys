# TEAM7 A–φ 测试战役总表（合并记录）｜截至 2026-12-01

**过线冻结 case** →  
`tests/extra_source_and_tests/3d_examples/test_3d_aphi_ck_team7_native_geometry_bz_reference_probe/FROZEN_FB08_FOUR_L2_PASS.md`

**A2-90 诊断收束** → [`SUMMARY_A2_PHASE90_DIAGNOSTIC_2026-12-01.md`](SUMMARY_A2_PHASE90_DIAGNOSTIC_2026-12-01.md)

门控：A1/A2 × 0°/90° 相对 L₂ **均 ≤10%**（`max_of_four`）。

---

## 1. 生产过线链（达成）

| ID | 内容 | 结论 | max₄ / 备注 |
| --- | --- | --- | --- |
| R0 fb08 | 生产基线快照 | 冻结输入 | 历史入 git ≈10.24%；本机复跑曾 ~11%（nearest） |
| D0 | 单机基线锁定 | 完成 | — |
| D1 | 导电 BS 读出 | **否决** | 不优于 curl |
| D2 | nearest / kernel / linear | 证据 | kernel/linear ≈9.76%；nearest ≈11.12% |
| D3 | 固化 kernel 复跑 | **通过** | ≈9.75–9.76% |
| E0/E1 | 冻结打包 / 采样自检 | **通过** | — |
| E2 | 默认 kernel（不设 env） | **通过** | ≈**9.74%** |
| V0–V2 | 论文复核 / 双卡 / 独立快照 | **通过** | 同口径过线 |
| **FROZEN** | fb08 + kernel，诊断旋钮全关 | **冻结** | 见 test 目录标记 |

---

## 2. 否决 / 无效杠杆（摘要）

| 族 | ID | 结论 |
| --- | --- | --- |
| plate 1.5 / h_match | R3 / B2 / P3 | 不作 ≤10% 杠杆 |
| φ 自由绝缘直挂 | R2 等 | 焦耳熄灭 |
| C1 全场 BS A_src | C1 / F7 | ~30% 否决 |
| 壳层 Aτ BC | F9 | 真空改善不足 |
| Jn / 切向 Jn 当主刀 | F3–F5 | 否决 |
| 真空→BS 替换 α | B5 | 仍卡 A2 90° |
| 全局 / 顶壳 / 深度 / 零和 σ | A2S7–S13 | A2 可动但 A1 先破或饱和 |
| 关 ∇φ / div(σA) | A2S9 | ∇φ 必需；关掉更差 |
| 相位×bulk σ | A2S16 | 一律破 A1 |

---

## 3. A2–B2 90° 同解诊断（A2S0–S16）

| ID | 内容 | 结论 |
| --- | --- | --- |
| S0–S2 | 同解导出 / 探针 / 板分区 | 正式读出 OK；欠幅非探针 |
| S3 | 谐波 sandwich 厚度 | 未指向 plate1.5 |
| S4 | face_top BS 消融 | ×1.27 可闭合归因 gap |
| S5–S6 | 顶面 A 连续 / sandwich | Contact 非必然坏；强涡流下跳变更像屏蔽 |
| S7–S8 | σ↑↓ + CPU 相位 | σ↑伤 90°；CPU +15°/虚部×1.27 |
| S9 | 耦合 A/B | 耦合必需 ≠ 欠幅根因 |
| S10–S13 | 局部/深度/零和 σ | 薄壳惰性；中深软杠杆饱和；零和不如 bulk↓ |
| S14–S15 | 顶面 reaction 相位 θ | **+θ 抬 A2**；门控天花板 θ≈8°/11° |
| S16 | θ×bulk σ | 破 A1 → **关闭调参扫** |

诊断天花板（非生产）：θ≈8°（max₄≈9.26%）或 θ≈11°（A2 最贴）。生产默认 **θ=0**。

---

## 4. 早期 R/P 与真空地板（原 P1/P2/P3 / A-V / FREEZE 纪要）

| ID | 结论 |
| --- | --- |
| R0（11-29） | nearest 口径 max≈**10.24%**（当时未过 10%） |
| R0T | 收紧 GMRES tol **无增益** |
| P1 | 真空 SPH vs 同 J 粒子 BS ≈**10.7%** 地板 |
| A-V1/V2 | curl(A_BS)≈2%；真空 SPH vs BS ≈11–12% |
| P2 盒子 | const-A 自由绝缘 **通过**；直挂 TEAM7 **否决**（R2） |
| P3 平板 | Bx 随 dp 收敛至 ≈2.4%@1.5 mm；TEAM7 plate1.5 **失败** |
| FREEZE 11-30 | kernel 默认 → **过线**（并入 §1 D3/E2） |

## 5. 论文验证 / 收束（原 SUMMARY_PAPER / PAPER_CLOSEOUT）

| 主张 | 证据 |
| --- | --- |
| 四项 ≤10% 可复现 | V0/V1/V2 max≈9.70–9.77%；跨卡差 ≲0.3% |
| 读出 | nearest~11%；Shepard/kernel 为生产默认；E1 解析采样通过 |
| A2 90° 残差 | 126+144 mm 约占该相位能量 ~50%；三采样同向欠幅 |
| 真空地板 | SPH vs BS ≈11–12%，覆盖门控量级 |
| 已否决 | 见 §2 |

## 6. 小系统 / Contact 门（B 轨）

| ID | 结论 |
| --- | --- |
| B0 | 回归门绿 |
| B1.0–B1.2 | 等距/2:1 sandwich 可解；未复现 R3 崩溃 |
| B3–B5 | 漂移真；vac→BS α 仍卡 A2 90° |

## 7. 产物口径

- **追踪**：源码、本目录少量 markdown、`baselines/reference/`、`scripts/report_four_l2.py`。  
- **不追踪 / 已删**：计算结果、诊断 `run_*.sh`、分步 FINDINGS/FREEZE/PAPER 散文件。  
- **过线复现**：test 目录 `run_frozen_fb08_four_l2_pass.sh`。  
- **历史长计划**：`docs/electromagnetic_aphi/archive_plans/`。
