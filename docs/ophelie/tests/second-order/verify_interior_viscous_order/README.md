# KEEP · 内域粘性二阶验证包

**标记：`KEEP`（最终交付之一）**  
设计：甲方只需 **参数表 + 输出 CSV + 复算脚本**，不必跑带壁 Poiseuille。

```text
verify_interior_viscous_order/
  PARAMETERS.md
  recompute_order.py
  data/metrics.csv
  data/particles_dp*.csv
```

```bash
cd /home/ubuntu/worktrees/Ophelie-software/docs/ophelie/tests/second-order/verify_interior_viscous_order
python3 recompute_order.py
```

实测拟合斜率 ≈ **1.98**。详见 `PARAMETERS.md` 与上级 [`DEVELOPMENT_LOG.md`](../DEVELOPMENT_LOG.md)。

求解器复现（非交付必需；`extra_source_and_tests`，不改 `src/`）：

```bash
BIN=build-rushton/tests/extra_source_and_tests/2d_examples/test_2d_ophelie_verify_interior_viscous_spatial_order/bin/test_2d_ophelie_verify_interior_viscous_spatial_order
"$BIN" --levels=20,40,80 --out-dir=.../verify_interior_viscous_order/data --write-particles
```
