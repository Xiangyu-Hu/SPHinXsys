# OPHELIE Windows 桌面软件（按任务书：Qt + VTK）

## 主路径（任务书）

见 **[desktop/INSTALL_WINDOWS_QT_VTK.md](desktop/INSTALL_WINDOWS_QT_VTK.md)**：

1. 安装 Qt 6（aqt）
2. 安装 VTK with Qt（vcpkg `vtk[qt]`）
3. 编译 `docs/ophelie/software/windows/desktop` → `ophelie_desktop_qt.exe`
4. 三维视窗加载 STL/VTP，并冒烟调用 `D:\sxbuild` 求解器

示例工况：`examples/natural-convection`、`examples/mechanical-stirring`。

## 口径提醒

- 搅拌：`elastic_driven`；短窗 ≠ 整圈 PASS
- F1 规定热 ≠ 已算 EM
- 30 kW = 电源输入

## 备注

`ophelie_desktop/` 下曾有一份 Python 临时壳，仅作早期联调；正式交付以 `desktop/`（Qt+VTK）为准。
