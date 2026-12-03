# ophelie-cad-import

独立 STEP/IGES → STL 转换工具。Qt 桌面与 SYCL 求解器不链接 OCCT。

## 构建（本机）

```bash
cd docs/ophelie/software/linux_src/cad_import
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release \
  -DOPHELIE_OCCT_ROOT=/home/ubuntu/vcpkg/installed/x64-linux
cmake --build build -j
cp -f build/ophelie-cad-import ../bin/ophelie-cad-import
```

当前验证版本：OCCT **7.8.1**（vcpkg `x64-linux`，静态链接进该工具）。

也可用环境变量：`OPHELIE_OCCT_ROOT`。

## 调用合同

```text
ophelie-cad-import --version
ophelie-cad-import --input <file> --output <out.stl> --report <report.json> \
  --output-unit mm --linear-deflection-m 1e-4 --angular-deflection-rad 0.2 \
  --mode volume
```

默认 `--output-unit mm`，与既有客户端 STL（VTK 侧 mm→m、+Y→+Z）入口一致。

## 约束

本目录与 `linux_src/desktop` 的改动不得影响仓库根目录 `src/`（SPHinXsys 库）。
