# OPHELIE 二次开发槽（浮力 / 桨本构）

客户端扩展走「改头文件 + 重编二进制」，**不是** Fluent 热加载 `.so`。但**甲方不必后台手工改仓库**：桌面软件内提供「二次开发…」对话框（材料浮力旁 / 桨本构旁 / 高级页），驱动 `coldcrucible-solver secondary-dev`。

改动落在 `tests/extra_source_and_tests/extra_src/shared/electromagnetic_ophelie/` 槽文件，勿改 `src/`。

## 0. 甲方在软件里怎么操作

1. 打开桌面 → **二次开发…** → **导出官方模板**到任意文件夹。  
2. 用编辑器只改 `CLIENT SECONDARY DEVELOPMENT` 区域，保存 `.h`。  
3. 回到对话框 → **导入并应用**（浮力或桨本构）。软件会校验标记并覆盖槽文件（保留 `.bak`）。  
4. 点 **重新编译**（浮力 → `nc_run`；本构 → `stir_f0`/`stir_f1`）。需本机有 `OPHELIE_BUILD` CMake 构建树。  
5. 工况参数选 **自定义浮力 / 自定义本构**，保存后开始计算。

CLI 等价：

```bash
coldcrucible-solver secondary-dev export --output ~/ophelie_udf_templates
coldcrucible-solver secondary-dev import --kind buoyancy --file ~/ophelie_udf_templates/electromagnetic_ophelie_user_buoyancy.h
coldcrucible-solver secondary-dev rebuild --kind buoyancy
coldcrucible-solver secondary-dev status
```

## 1. 自然对流浮力（NC）

| 项 | 内容 |
|---|---|
| 编辑文件 | `electromagnetic_ophelie_user_buoyancy.h` → `UserBuoyancyForceCK::UpdateKernel::update` |
| 命名枚举 | `electromagnetic_ophelie_buoyancy_models.h`：`boussinesq` / `none` / `custom` |
| case.json | `material.buoyancy_model` |
| CLI | `--buoyancy-model=boussinesq\|none\|custom` |
| 桌面 | 「材料」→「浮力模型」+「二次开发…」 |
| 重编目标 | `test_3d_ophelie_french_natural_convection_frozen_q`（`nc_run`） |

默认 `boussinesq`。选 `custom` 前须导入模板并重编；未改即选 custom 行为仍等同 Boussinesq。

## 2. 弹性桨本构（搅拌高级路径）

| 项 | 内容 |
|---|---|
| 编辑文件 | `electromagnetic_ophelie_user_solid.h` → `OphelieUserPaddleSolid::StressPK2` 等 |
| 命名枚举 | `electromagnetic_ophelie_paddle_constitutive.h`：`neo_hookean` / `custom` |
| case.json | `stirring.paddle_constitutive` |
| CLI | `--paddle-constitutive=neo_hookean\|custom` |
| 桌面 | 「基本」→「桨本构」+「二次开发…」（仅弹性桨可见） |
| 重编目标 | `test_3d_ophelie_client_stirring_f0_elastic_fsi`、`test_3d_ophelie_client_stirring_f1_heated_elastic` |

刚体桨（产品默认）不走本构槽。

## 3. 口径

- 自定义律为工程扩展槽，**勿标文献 PASS**。  
- 桌面「自定义」只切换运行时选择；**导入后必须点重编**才进入新二进制。  
- 纯安装包若无源码构建树，重编会提示 `BUILD_DIR_MISSING`，需交付带 `OPHELIE_BUILD` 的开发机环境。  
- `run.py` 从 `case.json` 透传 flag；旧二进制若不识别会报未知参数。
