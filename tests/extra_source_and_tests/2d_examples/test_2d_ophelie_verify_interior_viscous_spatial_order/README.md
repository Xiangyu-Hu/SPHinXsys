# KEEP · OPHELIE · 二维内域粘性空间收敛阶（无壁）

**标记：`KEEP`（最终二阶验证算例之一）**

- **Case ID**：`verify_interior_viscous_order`
- 甲方交付：`docs/ophelie/tests/second-order/verify_interior_viscous_order/`
- 算子：`VelocityGradient`（LGC）→ 局部 `div[μ(G+Gᵀ)]`（本目录实现，不改 `src/`）

```bash
BUILD=build-rushton
cmake --build "$BUILD" --target test_2d_ophelie_verify_interior_viscous_spatial_order -j
BIN="$BUILD/tests/extra_source_and_tests/2d_examples/test_2d_ophelie_verify_interior_viscous_spatial_order/bin/test_2d_ophelie_verify_interior_viscous_spatial_order"
"$BIN" --levels=20,40,80 --out-dir=<out> --write-particles
```
