# Zheng Fig.12 双层共轭传热（正式验证算例）

- **ID / 版本**：`zheng_fig12_z2_n48` / `1.0.0`（见 `case_manifest.json`）
- **文献**：Zheng et al., *IJHMT* 82 (2015) §3.3 Fig.12(b)(c)，DOI [10.1016/j.ijheatmasstransfer.2014.11.052](https://doi.org/10.1016/j.ijheatmasstransfer.2014.11.052)
- **本目录为唯一求解入口**（勿在 `docs/` 下求解）

## 固定参数

```text
--layers two --mode coupled --n 48 --end-time 80.1
```

物性（算例量）：`rho=1, cp=1, mu=0.01, kf=0.015, ks=0.005, ax=1, c0=31.25`  
几何：X∈[0,3] 周期（论文 z）；流体 Y∈[−0.5,0]，固体 Y∈[0,0.5]；底 T=1、顶 T=0。

## 编译与运行

```bash
./tests/extra_source_and_tests/2d_examples/test_2d_ophelie_zheng_fig12_cht/scripts/run_case.sh build
./tests/extra_source_and_tests/2d_examples/test_2d_ophelie_zheng_fig12_cht/scripts/run_case.sh run
```

默认输出在 build 树：`.../bin/output_z2_n48/`（`profiles.csv`、`resolved_config.json`、`solver_report.json`）。  
**运行输出不入库。**

## 目录说明

| 路径 | 内容 |
|---|---|
| `test_2d_ophelie_zheng_fig12_cht.cpp` | 求解器 |
| `CMakeLists.txt` | 构建 |
| `case_manifest.json` | 冻结配置 |
| `reference/` | 文献对照表（非本次运行结果） |
| `scripts/run_case.sh` | 编译/运行 |
| `scripts/compare_profiles.py` | 可选离线对照工具（非正式判定） |

甲方自行用 `profiles.csv` 对照 `reference/`；本仓库不内置通过判定。
