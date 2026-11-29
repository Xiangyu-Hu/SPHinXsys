# 共轭换热验证（文档指针）

本目录**不存放算例、不求解、不入库运行结果**。

| 正式内容 | 路径 |
|---|---|
| Zheng Fig.12 双层 Z2 n48 | `tests/extra_source_and_tests/2d_examples/test_2d_ophelie_zheng_fig12_cht/` |
| 前期共轭方腔（开发） | `tests/extra_source_and_tests/2d_examples/test_2d_ophelie_conjugate_cavity/` |

```bash
./tests/extra_source_and_tests/2d_examples/test_2d_ophelie_zheng_fig12_cht/scripts/run_case.sh build
./tests/extra_source_and_tests/2d_examples/test_2d_ophelie_zheng_fig12_cht/scripts/run_case.sh run
```

参数与对照表见该正式目录下的 `case_manifest.json`、`README.md`、`reference/`。  
本地历史跑数、kit zip、frozen 副本仅留在本机，已被 `.gitignore` 排除。
