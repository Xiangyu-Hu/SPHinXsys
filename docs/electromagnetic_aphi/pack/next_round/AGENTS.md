# Cursor 入口 — TEAM7 过线冻结

1. 读 [`SUMMARY.md`](SUMMARY.md)  
2. 过线复现：  
   `tests/extra_source_and_tests/3d_examples/test_3d_aphi_ck_team7_native_geometry_bz_reference_probe/run_frozen_fb08_four_l2_pass.sh`  
3. 战役总表：[`TEST_CAMPAIGN_LOG.md`](TEST_CAMPAIGN_LOG.md)  
4. A2 诊断：[`SUMMARY_A2_PHASE90_DIAGNOSTIC_2026-12-01.md`](SUMMARY_A2_PHASE90_DIAGNOSTIC_2026-12-01.md)  
5. 源码：[`CODE_MAP.md`](CODE_MAP.md)

```bash
source /opt/intel/oneapi/setvars.sh
export ONEAPI_DEVICE_SELECTOR=cuda:1
cd /home/yongchuan/sphinxsys
bash tests/extra_source_and_tests/3d_examples/test_3d_aphi_ck_team7_native_geometry_bz_reference_probe/run_frozen_fb08_four_l2_pass.sh
```

口径：符号 `(1,-1)`；`TEAM7_PHI_FREE_INSULATION=0`；参考 `baselines/reference/` 或 test `reference_data/team7/`。
