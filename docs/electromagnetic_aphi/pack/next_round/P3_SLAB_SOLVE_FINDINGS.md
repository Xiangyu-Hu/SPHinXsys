# P3：19 mm 谐波平板 — 完整 Ay Dirichlet 求解

## 实现

| 组件 | 路径 |
| --- | --- |
| Helper | `aphi_slab_harmonic_helpers.h` |
| 测试 | `test_3d_aphi_ck_slab_harmonic_solve_ay` |
| 脚本 | `run_P3_slab_harmonic_solve.sh` → `reports/P3_slab_solve/` |

## 实测（已跑）— **通过**

| dp | particles | rms_bx | rms_jy / rms_ay | power_rel | true_rel | passed |
| --- | --- | --- | --- | --- | --- | --- |
| 6 mm | 1083 | **14.5%** | 0.14% | 0.20% | 4e-5 | 1 |
| 3 mm | 8664 | **7.9%** | 0.34% | 0.37% | 1e-4 | 1 |
| 1.5 mm | 75088 | **2.4%** | 0.26% | 0.20% | 4e-4 | 1 |

- Bx（curl 重构）单调收敛 14.5→7.9→2.4%，与历史 **inject-only** 14%/8%/2.5% 同量级  
- Ay / Jy（φ=0，J=-iωσA）已 ≪5%；功率 ≪5%  
- 最细档满足计划内部参考：**复场 Bx 2.4%≤5%，功率 0.2%≤5%**

解读：完整 BVP 求解成立；**Bx 误差主因是 curl/分辨率，不是未解扩散方程**。TEAM7 板 3 mm 量级应对应 ~8% 量级的板内 B 重构误差预算。

## 下一步

1. **板独立 dp / R3**：冻结线圈+MR 空气，板 3→1.5 mm 对照四项 L₂（尤其 A2 90°）。  
2. P2 TEAM7 自由绝缘保持关。
