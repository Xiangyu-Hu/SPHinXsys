# TEAM7 对照与冻结基线数据（入 git）

小体积探针 / 参考 / 摘要，供复算四项 L₂ 与交接对照。  
**不含** reload 粒子、大粒子 CSV、完整 `reports/` 日志。

| 目录 | 内容 |
| --- | --- |
| `reference/` | 实验 Bz 参考（A1/A2，mT）与探针定义；与 `tests/.../reference_data/team7` 同源 |
| `R0_fb08/` | 冻结生产复跑探针 + `four_l2.txt`（max≈10.24%） |
| `W7C_frozen/` | 历史 W7C fb08 探针（R0 脚本对照用） |
| `A_source_curl/` | A-V1/A-V2 摘要与 vs BS 逐点 CSV |
| `C0b/` | 真空 A_src 分裂代数诊断摘要 |

复算四项示例：

```bash
python3 ../scripts/report_four_l2.py \
  --a1-probe R0_fb08/probe_A1_B1_Bz.csv \
  --a2-probe R0_fb08/probe_A2_B2_Bz.csv \
  --a1-ref reference/TEAM7_Bz_A1_B1_reference_mT.csv \
  --a2-ref reference/TEAM7_Bz_A2_B2_reference_mT.csv \
  --label R0_fb08_check
```
