# Cursor：TEAM7 A–φ（`feature/electromagnetic`）

**日常入口** → [`pack/next_round/AGENTS.md`](pack/next_round/AGENTS.md)  
**一页状态** → [`pack/next_round/SUMMARY.md`](pack/next_round/SUMMARY.md)  
**文档总览** → [`README.md`](README.md)

## 当前状态

四项 L₂ ≤10% **已冻结过线**：fb08 + 默认 Shepard kernel。  
复现：

```bash
source /opt/intel/oneapi/setvars.sh
export ONEAPI_DEVICE_SELECTOR=cuda:1
cd /home/yongchuan/sphinxsys
bash tests/extra_source_and_tests/3d_examples/test_3d_aphi_ck_team7_native_geometry_bz_reference_probe/run_frozen_fb08_four_l2_pass.sh
```

历史 stage/Cursor 长计划在 [`archive_plans/`](archive_plans/)。不要再扫 TEAM7 σ / reaction 相位。
