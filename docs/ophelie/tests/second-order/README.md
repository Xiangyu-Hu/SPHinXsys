# 空间二阶精度验证（最终保留）

**状态：`KEEP` — 仅保留下列两个甲方交付包。**

| 包 | 说明 | 拟合斜率 |
|---|---|---:|
| [`verify_interior_viscous_order/`](./verify_interior_viscous_order/) | 内域粘性（无壁） | ≈ 1.98 |
| [`verify_interior_heat_order/`](./verify_interior_heat_order/) | 内域导热（无壁） | ≈ 1.93 |

- 运行 / 输出 / 对比说明：[`CASE_GUIDE_zh.md`](./CASE_GUIDE_zh.md)  
- 开发过程汇总：[`DEVELOPMENT_LOG.md`](./DEVELOPMENT_LOG.md)  

其余中间算例与结果已清理。
