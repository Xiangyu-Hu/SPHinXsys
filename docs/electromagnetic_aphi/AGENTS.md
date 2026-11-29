# Cursor：TEAM7 A–φ（`feature/electromagnetic`）

**先读**：[pack/next_round/HANDOFF_4090_2026-11-29.md](pack/next_round/HANDOFF_4090_2026-11-29.md)  
**对照数据**：[pack/next_round/baselines/](pack/next_round/baselines/)  
**执行细节**：[pack/next_round/AGENTS.md](pack/next_round/AGENTS.md)

## 我们在做什么

Laplace 型 A–φ + Contact GMRES，目标 TEAM7 两条测线 × 两相位 **四项相对 L₂ ≤10%**。  
冻结最佳 fb08 约 **10.2%**；A-V2 证明 curl 只剩 ~2%，瓶颈是有限域源场。C0/C0b 证明分裂代数正确，但真空 `A_src` 无增益。

## 现在该做什么

在 4090 上跑 **C1**（开放空间 Biot–Savart `A_src` + 导电 `A_ind`）：

```bash
bash docs/electromagnetic_aphi/pack/next_round/run_C1_bs_source_induction.sh
```

用 `baselines/reference/` 与 `baselines/R0_fb08/` 对照新 `four_max`。C1 若改善再保留；否则按 HANDOFF 转 B（接触/绝缘）或评估全场 BS。
