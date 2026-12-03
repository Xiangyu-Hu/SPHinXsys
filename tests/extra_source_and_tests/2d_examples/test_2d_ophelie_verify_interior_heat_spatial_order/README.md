# KEEP · OPHELIE · 二维内域导热空间收敛阶（无壁）

**标记：`KEEP`（最终二阶验证算例之一）**

- **Case ID**：`verify_interior_heat_2d_spatial_order`
- **用途**：与粘性内域包同构的内域算子定阶；甲方交付见  
  `docs/ophelie/tests/second-order/verify_interior_heat_order/`

```bash
BUILD=build-rushton
cmake --build "$BUILD" --target test_2d_ophelie_verify_interior_heat_spatial_order -j
BIN="$BUILD/tests/extra_source_and_tests/2d_examples/test_2d_ophelie_verify_interior_heat_spatial_order/bin/test_2d_ophelie_verify_interior_heat_spatial_order"
"$BIN" --levels=20,40,80 --out-dir=<out> --write-particles
```
