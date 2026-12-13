# Windows：按任务书安装 Qt + VTK 并编译桌面程序

目标：Qt Widgets 主窗口 + VTK 三维视窗（STL/VTP）+ 调用 `D:\sxbuild` 求解器。

## 1. 安装 Qt 6（二进制，推荐）

在 **cmd** 中：

```bat
python -m pip install -U aqtinstall

mkdir C:\Qt
python -m aqt install-qt windows desktop 6.8.3 win64_msvc2022_64 -O C:\Qt
```

装完后应有：`C:\Qt\6.8.3\msvc2022_64`

验证：

```bat
dir C:\Qt\6.8.3\msvc2022_64\bin\qmake.exe
```

> 若 `win64_msvc2022_64` 不可用，可改试 `win64_msvc2019_64`。

## 2. 安装 VTK（带 Qt 支持，vcpkg）

耗时较长，请本机执行：

```bat
cd /d D:\VCPKG\vcpkg
vcpkg install vtk[qt]:x64-windows --recurse
```

装完验证：

```bat
dir D:\VCPKG\vcpkg\installed\x64-windows\share\vtk
```

## 3. 配置并编译桌面程序

仍用 **已初始化 VS +（可选）oneAPI 的 cmd**：

```bat
set CMAKE_PREFIX_PATH=C:\Qt\6.8.3\msvc2022_64;D:\VCPKG\vcpkg\installed\x64-windows
set Qt6_DIR=C:\Qt\6.8.3\msvc2022_64\lib\cmake\Qt6

cmake -G Ninja -S D:\SPHinXsys-Github\SPHinXsys-source\docs\ophelie\software\windows\desktop -B D:\sxbuild-desktop ^
    -DCMAKE_BUILD_TYPE=Release ^
    -DCMAKE_TOOLCHAIN_FILE=D:/VCPKG/vcpkg/scripts/buildsystems/vcpkg.cmake ^
    -DVCPKG_TARGET_TRIPLET=x64-windows ^
    -DCMAKE_PREFIX_PATH=%CMAKE_PREFIX_PATH%

cmake --build D:\sxbuild-desktop -j 8
```

## 4. 运行

必须用 **vcpkg 的 Qt**（与 VTK/`vtk[qt]` 同一套），不要把 aqt 的 `C:\Qt\...` 或 VisIt 的 Qt 放在 PATH 最前：

```bat
set OPHELIE_BUILD_ROOT=D:\sxbuild
set PATH=D:\VCPKG\vcpkg\installed\x64-windows\bin;%PATH%
set QT_PLUGIN_PATH=D:\VCPKG\vcpkg\installed\x64-windows\Qt6\plugins
D:\sxbuild-desktop\ophelie_desktop_qt.exe
```

或直接：

```bat
D:\SPHinXsys-Github\SPHinXsys-source\docs\ophelie\software\windows\desktop\run_desktop.bat
```

界面中：
1. 选 `natural-convection` / `mechanical-stirring`
2. 检查输入
3. 三维视窗应自动尝试加载坩埚 STL；也可手动「加载 STL/VTP」
4. 运行冒烟求解（CPU：`SPHINXSYS_SYCL_DEVICE=cpu`）

## 口径提醒

- 搅拌：`elastic_driven`，短窗 ≠ 整圈
- F1 规定热 ≠ 已算 EM
- 30 kW = 电源输入
