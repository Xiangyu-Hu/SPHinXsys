# Bohl Re=8 窄板速度验证（保留档）

保留误差最小的一档：R4 dualray、周期 k1、测线 ray A。目标是 Bohl（2007）Fig. 3 四相位有符号切向速度相对 L2 ≤ 10% 且 17/17。没有达到。Couette、环形、薄板和 R5 已删除。仿真采样、逐点残差和运行目录也已删除，不入库。

| 相位 φ | 配对 | 相对 L2 | 近桨 | 桨外 | 判定 |
| --- | ---: | ---: | ---: | ---: | --- |
| 0.008 | 17/17 | 41.9% | 27.6% | 93.3% | FAIL |
| 0.258 | 16/17 | **21.0%** | 7.8% | 37.4% | INCOMPLETE |
| 0.508 | 17/17 | 35.0% | 15.6% | 52.7% | FAIL |
| 0.758 | 17/17 | 35.2% | 12.2% | 56.7% | FAIL |

最接近的是 φ=0.258 的 21.0%，少 1 点，不能算通过。基线 k3 四相位是 28.0% / 26.7% / 33.9% / 39.4%，都高于 21.0%。误差主要在桨外。

文献点只保留一份：`tests/extra_source_and_tests/3d_examples/ophelie_bohl_flat_plate_re8/reference/fig3_re8_reference.csv`，重绘在同目录 `fig3_re8_digitized.png`。读图说明是 `FIG3_DATA_README_zh.md`。算例是 `test_3d_bohl_flat_plate_re8_glass_relax` 与 `test_3d_bohl_flat_plate_re8_rigid`。
