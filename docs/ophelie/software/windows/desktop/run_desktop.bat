@echo off
setlocal EnableExtensions
REM Run ophelie_desktop_qt with vcpkg Qt + Intel icx runtime DLLs.
REM Avoid unquoted (x86) paths inside IF (...) blocks — they break cmd parsing.

set "VCPKG_ROOT=D:\VCPKG\vcpkg\installed\x64-windows"
set "ONEAPI_COMPILER_BIN=C:\Program Files (x86)\Intel\oneAPI\compiler\2025.3\bin"
if not exist "%ONEAPI_COMPILER_BIN%\libmmd.dll" set "ONEAPI_COMPILER_BIN=C:\Program Files (x86)\Intel\oneAPI\2025.3\bin"
if not exist "%ONEAPI_COMPILER_BIN%\libmmd.dll" set "ONEAPI_COMPILER_BIN=C:\Program Files (x86)\Intel\oneAPI\compiler\latest\bin"
if not exist "%ONEAPI_COMPILER_BIN%\libmmd.dll" (
  echo Missing libmmd.dll. Install/load Intel oneAPI compiler runtime.
  exit /b 1
)

set "PATH=%ONEAPI_COMPILER_BIN%;%VCPKG_ROOT%\bin;%PATH%"
set "QT_PLUGIN_PATH=%VCPKG_ROOT%\Qt6\plugins"
set "OPHELIE_BUILD_ROOT=D:\sxbuild"
set "OPHELIE_BUILD=D:\sxbuild"
set "OPHELIE_EXAMPLES_ROOT=%~dp0..\examples"
set "OPHELIE_CAD_IMPORT=%~dp0..\bin\ophelie-cad-import.exe"
if not exist "%OPHELIE_CAD_IMPORT%" set "OPHELIE_CAD_IMPORT=D:\sxbuild-cad-import\Release\ophelie-cad-import.exe"
set "SPHINXSYS_SYCL_DEVICE=cpu"
set "ONEAPI_DEVICE_SELECTOR=opencl:cpu"
set "OPHELIE_DEFAULT_BACKEND=sycl_cpu"

if not exist "D:\sxbuild-desktop\ophelie_desktop_qt.exe" (
  echo Missing D:\sxbuild-desktop\ophelie_desktop_qt.exe
  echo Build first, then re-run this script.
  exit /b 1
)

start "" /D "D:\sxbuild-desktop" "D:\sxbuild-desktop\ophelie_desktop_qt.exe"
endlocal
