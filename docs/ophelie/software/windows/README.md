# OPHELIE Windows 软件工作区

> **PLATFORM: WINDOWS-ONLY** — 可与 `docs/ophelie/software/linux_src/` 并存且允许差异。  
> 验证算例物理默认值（`end-time` 等）与 Linux 正式案对齐；产品差异仅在后端/UI/打包路径。  
> 运行结果、`reload/`、`output/`、安装包 stage **永不入库**（见本目录 `.gitignore`）。

本目录存放 **Windows 本机桌面软件** 相关内容，与 GitHub 上
`docs/ophelie/software/linux_src/`（Linux 成熟桌面）并列，避免路径冲突。

> 构建产物、运行结果、安装包 stage **不入库**。求解器构建在仓库外的
> `D:\sxbuild`，桌面构建在 `D:\sxbuild-desktop`，试用包输出在 `D:\ophelie-dist`。  
> 对上游 `src/` 的 Windows 补丁放在 `tests/extra_source_and_tests/extra_src/shared/windows_port/`，**禁止直接改 `src/`**。

## 目录

| 路径 | 说明 |
|---|---|
| [`desktop/`](desktop/) | Qt6 + VTK 桌面源码、`run_desktop.bat`、`pack_windows_zip.ps1` |
| [`examples/`](examples/) | Windows 预设 `case.json`（自然对流 / 机械搅拌） |
| [`scripts/`](scripts/) | 辅助启动脚本 |
| [`ophelie_desktop_py_ref/`](ophelie_desktop_py_ref/) | 早期 Python 壳（仅参考，非交付） |

## 文档（已收敛）

| 文档 | 用途 |
|---|---|
| [OPHELIE_WINDOWS_SOFTWARE_WORK_SUMMARY_2026-11-23.md](OPHELIE_WINDOWS_SOFTWARE_WORK_SUMMARY_2026-11-23.md) | **总复盘**：做了什么、工具、踩坑、打包（含原 UI 推进要点） |
| [OPHELIE_WINDOWS_SYCL_CPU_CURSOR_START_GUIDE_2026-11-22.md](OPHELIE_WINDOWS_SYCL_CPU_CURSOR_START_GUIDE_2026-11-22.md) | 开工环境与 W0–W3 清单 |
| [desktop/INSTALL_WINDOWS_QT_VTK.md](desktop/INSTALL_WINDOWS_QT_VTK.md) | Qt/VTK 安装与编译步骤 |
| [README_WINDOWS.md](README_WINDOWS.md) | 早期任务书路径摘要（保留） |

原先单独的 `OPHELIE_WINDOWS_DESKTOP_UI_PROGRESS_2026-11-22.md` 已并入总复盘中的推进表与验收记录，不再另维护。

## 日常命令

```bat
REM 编译桌面（需已配置 VS + vcpkg Qt/VTK）
cmake -G Ninja -S docs\ophelie\software\windows\desktop -B D:\sxbuild-desktop ...
cmake --build D:\sxbuild-desktop -j 8

REM 启动（注入 oneAPI + vcpkg Qt）
docs\ophelie\software\windows\desktop\run_desktop.bat

REM 打试用 zip
powershell -ExecutionPolicy Bypass -File docs\ophelie\software\windows\desktop\pack_windows_zip.ps1
```

## Windows 默认计算后端

- **默认 SYCL CPU**（`SPHINXSYS_SYCL_DEVICE=cpu`，`ONEAPI_DEVICE_SELECTOR=opencl:cpu`）。
- UI 仍可选手动 GPU；无 CUDA GPU 时不得静默改 CPU（显式选 CPU 才是产品路径）。
- `coldcrucible_solver` 在 Windows 上 `DEFAULT_BACKEND=sycl_cpu`（可用 `OPHELIE_DEFAULT_BACKEND` 覆盖）。

## CAD：STEP / IGES → STL（OCCT）

独立工具（桌面不链接 OCCT）：

```bat
cmake -S docs\ophelie\software\linux_src\cad_import -B D:\sxbuild-cad-import ^
  -DOPHELIE_OCCT_ROOT=D:/VCPKG/vcpkg/installed/x64-windows ^
  -DCMAKE_TOOLCHAIN_FILE=D:/VCPKG/vcpkg/scripts/buildsystems/vcpkg.cmake ^
  -DVCPKG_TARGET_TRIPLET=x64-windows
cmake --build D:\sxbuild-cad-import --config Release -j 8
```

冒烟：

```bat
D:\sxbuild-cad-import\Release\ophelie-cad-import.exe --version
REM → STEP/IGES 转 STL；桌面「导入几何」会自动调用
```

工具副本：`windows/bin/ophelie-cad-import.exe`。运行需 vcpkg `bin` 中的 OCCT DLL。

## 与 Linux 的关系

- Linux 桌面源码：`docs/ophelie/software/linux_src/`
- Windows 桌面源码：本目录 `desktop/`
- 求解器仍在仓库 `tests/extra_source_and_tests/...`，由 `D:\sxbuild` 编译；合入远程 `feature/EM-Biot-Savart` 后需重编再打 Windows 包。
