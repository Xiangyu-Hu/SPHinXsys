#Requires -Version 5.1
<#
.SYNOPSIS
  Stage a portable OPHELIE Windows CPU zip for client trial.

.EXAMPLE
  powershell -ExecutionPolicy Bypass -File docs\ophelie\software\windows\desktop\pack_windows_zip.ps1
#>
[CmdletBinding()]
param(
    [string]$DesktopBuild = 'D:\sxbuild-desktop',
    [string]$SolverBuild = 'D:\sxbuild',
    [string]$RepoRoot = 'D:\SPHinXsys-Github\SPHinXsys-source',
    [string]$WindowsSoftwareRoot = '',
    [string]$VcpkgBin = 'D:\VCPKG\vcpkg\installed\x64-windows\bin',
    [string]$VcpkgRoot = 'D:\VCPKG\vcpkg\installed\x64-windows',
    [string]$OneApiBin = '',
    [string]$OutRoot = 'D:\ophelie-dist',
    [string]$Stamp = (Get-Date -Format 'yyyy-MM-dd')
)

$ErrorActionPreference = 'Stop'

function Find-OneApiBin {
    $candidates = @(
        'C:\Program Files (x86)\Intel\oneAPI\compiler\2025.3\bin',
        'C:\Program Files (x86)\Intel\oneAPI\compiler\latest\bin',
        'C:\Program Files (x86)\Intel\oneAPI\2025.3\bin'
    )
    foreach ($c in $candidates) {
        if (Test-Path (Join-Path $c 'libmmd.dll')) { return $c }
    }
    throw 'Cannot find oneAPI compiler bin (libmmd.dll).'
}

function Ensure-Dir([string]$Path) {
    if (-not (Test-Path $Path)) {
        New-Item -ItemType Directory -Path $Path | Out-Null
    }
}

function Copy-FileTo([string]$Src, [string]$DstDir) {
    if (-not (Test-Path $Src)) { throw "Missing file: $Src" }
    Ensure-Dir $DstDir
    Copy-Item -LiteralPath $Src -Destination (Join-Path $DstDir (Split-Path $Src -Leaf)) -Force
}

function Copy-TreeFiltered([string]$Src, [string]$Dst, [string[]]$Include = @('*')) {
    if (-not (Test-Path $Src)) { throw "Missing dir: $Src" }
    Ensure-Dir $Dst
    Copy-Item -Path (Join-Path $Src '*') -Destination $Dst -Recurse -Force -ErrorAction SilentlyContinue
}

function Copy-Matching([string]$SrcDir, [string]$DstDir, [string[]]$Patterns) {
    Ensure-Dir $DstDir
    foreach ($pat in $Patterns) {
        Get-ChildItem -Path $SrcDir -Filter $pat -File -ErrorAction SilentlyContinue | ForEach-Object {
            Copy-Item -LiteralPath $_.FullName -Destination (Join-Path $DstDir $_.Name) -Force
        }
    }
}

function Resolve-Dumpbin {
    $vswhere = Join-Path ${env:ProgramFiles(x86)} 'Microsoft Visual Studio\Installer\vswhere.exe'
    if (Test-Path $vswhere) {
        $found = & $vswhere -latest -find '**/Hostx64/x64/dumpbin.exe' 2>$null | Select-Object -First 1
        if ($found) { return $found }
    }
    $fallback = 'C:\Program Files\Microsoft Visual Studio\2022\Community\VC\Tools\MSVC\14.16.27023\bin\HostX64\x64\dumpbin.exe'
    if (Test-Path $fallback) { return $fallback }
    return $null
}

function Get-PeDependents([string]$Dumpbin, [string]$PePath) {
    if (-not $Dumpbin) { return @() }
    $out = & $Dumpbin /DEPENDENTS $PePath 2>$null | Out-String
    $names = @()
    foreach ($line in ($out -split "`r?`n")) {
        if ($line -match '^\s+([A-Za-z0-9_\-\.]+\.dll)\s*$') {
            $names += $Matches[1]
        }
    }
    return $names
}

function Copy-ClosureDills {
    param(
        [string]$Dumpbin,
        [string[]]$SeedPes,
        [string[]]$SearchDirs,
        [string]$DstDir,
        [string[]]$ExtraNames = @()
    )
    Ensure-Dir $DstDir
    $skip = [System.Collections.Generic.HashSet[string]]::new([StringComparer]::OrdinalIgnoreCase)
    foreach ($s in @(
            'KERNEL32.dll', 'USER32.dll', 'GDI32.dll', 'ADVAPI32.dll', 'SHELL32.dll', 'SHLWAPI.dll',
            'ole32.dll', 'OLEAUT32.dll', 'COMDLG32.dll', 'COMCTL32.dll', 'WS2_32.dll', 'WINMM.dll',
            'IMM32.dll', 'SETUPAPI.dll', 'VERSION.dll', 'CRYPT32.dll', 'bcrypt.dll', 'ntdll.dll',
            'RPCRT4.dll', 'Secur32.dll', 'NETAPI32.dll', 'WTSAPI32.dll', 'USERENV.dll', 'dwmapi.dll',
            'UxTheme.dll', 'd3d11.dll', 'dxgi.dll', 'DWrite.dll', 'OPENGL32.dll', 'GLU32.dll',
            'PROPSYS.dll', 'IPHLPAPI.DLL', 'DNSAPI.dll', 'NSI.dll', 'DBGHELP.dll', 'PSAPI.DLL',
            'WINTRUST.dll', 'MSIMG32.dll', 'CFGMGR32.dll', 'DEVOBJ.dll', 'HID.DLL'
        )) { [void]$skip.Add($s) }

    $queue = [System.Collections.Generic.Queue[string]]::new()
    foreach ($p in $SeedPes) {
        if (Test-Path $p) { $queue.Enqueue((Resolve-Path $p).Path) }
    }
    foreach ($n in $ExtraNames) { $queue.Enqueue("NAME:$n") }

    $copied = 0
    $seenPe = [System.Collections.Generic.HashSet[string]]::new([StringComparer]::OrdinalIgnoreCase)
    while ($queue.Count -gt 0) {
        $item = $queue.Dequeue()
        $dllName = $null
        $dllPath = $null
        if ($item.StartsWith('NAME:')) {
            $dllName = $item.Substring(5)
        } else {
            if (-not $seenPe.Add($item)) { continue }
            foreach ($dep in (Get-PeDependents $Dumpbin $item)) {
                if ($skip.Contains($dep)) { continue }
                if ($dep -like 'api-ms-win-*') { continue }
                if ($dep -like 'ext-ms-*') { continue }
                $queue.Enqueue("NAME:$dep")
            }
            continue
        }

        if ($skip.Contains($dllName)) { continue }
        if ($dllName -like 'api-ms-win-*') { continue }
        $dstFile = Join-Path $DstDir $dllName
        if (Test-Path $dstFile) {
            $queue.Enqueue((Resolve-Path $dstFile).Path)
            continue
        }
        foreach ($dir in $SearchDirs) {
            $cand = Join-Path $dir $dllName
            if (Test-Path $cand) { $dllPath = $cand; break }
        }
        if (-not $dllPath) { continue }
        Copy-Item -LiteralPath $dllPath -Destination $dstFile -Force
        $copied++
        $queue.Enqueue((Resolve-Path $dstFile).Path)
    }
    return $copied
}

if (-not $OneApiBin) { $OneApiBin = Find-OneApiBin }
if (-not $WindowsSoftwareRoot) {
    $WindowsSoftwareRoot = Join-Path $RepoRoot 'docs\ophelie\software\windows'
}

$pkgName = "OPHELIE-Windows-CPU-$Stamp"
$stage = Join-Path $OutRoot $pkgName
$zipPath = Join-Path $OutRoot ($pkgName + '.zip')

Write-Host "Staging: $stage"
if (Test-Path $stage) { Remove-Item -LiteralPath $stage -Recurse -Force }
Ensure-Dir $stage
Ensure-Dir (Join-Path $stage 'bin')
Ensure-Dir (Join-Path $stage 'examples')
Ensure-Dir (Join-Path $stage 'runtime\windows_runs')

$desktopExe = Join-Path $DesktopBuild 'ophelie_desktop_qt.exe'
if (-not (Test-Path $desktopExe)) { throw "Desktop exe missing: $desktopExe" }
Copy-FileTo $desktopExe (Join-Path $stage 'bin')

# CAD import tool (STEP/IGES → STL); OCCT DLLs come from vcpkg bin via PATH in launcher.
$cadCandidates = @(
    (Join-Path $WindowsSoftwareRoot 'bin\ophelie-cad-import.exe'),
    'D:\sxbuild-cad-import\Release\ophelie-cad-import.exe'
)
$cadExe = $cadCandidates | Where-Object { Test-Path $_ } | Select-Object -First 1
if ($cadExe) {
    Copy-FileTo $cadExe (Join-Path $stage 'bin')
    Write-Host "Bundled CAD import: $cadExe"
} else {
    Write-Warning 'ophelie-cad-import.exe not found; STEP/IGES import will be unavailable in the zip.'
}

# --- Solver trees (keep sxbuild-relative paths) ---
$solverSpecs = @(
    @{ Rel = 'tests/extra_source_and_tests/3d_examples/test_3d_ophelie_client_nc_glass_relax'; NeedData = $true; DataFromRepo = $true },
    @{ Rel = 'tests/extra_source_and_tests/3d_examples/test_3d_ophelie_french_natural_convection_frozen_q'; NeedData = $false; DataFromRepo = $false },
    @{ Rel = 'tests/extra_source_and_tests/3d_examples/test_3d_ophelie_client_stirring_glass_relax'; NeedData = $true; DataFromRepo = $true },
    @{ Rel = 'tests/extra_source_and_tests/3d_examples/test_3d_ophelie_client_stirring_rigid_heated'; NeedData = $false; DataFromRepo = $false },
    @{ Rel = 'tests/extra_source_and_tests/3d_examples/test_3d_ophelie_client_stirring_f0_elastic_fsi'; NeedData = $false; DataFromRepo = $false },
    @{ Rel = 'tests/extra_source_and_tests/3d_examples/test_3d_ophelie_client_stirring_f1_heated_elastic'; NeedData = $false; DataFromRepo = $false },
    # Validation menu binaries (optional: skip if missing on this machine)
    @{ Rel = 'tests/extra_source_and_tests/3d_examples/test_3d_ophelie_analytic_cylinder_skin'; NeedData = $false; DataFromRepo = $false; Optional = $true },
    @{ Rel = 'tests/extra_source_and_tests/3d_examples/test_3d_ophelie_french_stirring_glass_relax'; NeedData = $false; DataFromRepo = $false; Optional = $true },
    @{ Rel = 'tests/extra_source_and_tests/3d_examples/test_3d_ophelie_french_stirring_em'; NeedData = $false; DataFromRepo = $false; Optional = $true },
    @{ Rel = 'tests/extra_source_and_tests/3d_examples/test_3d_fzg_typec_piv_ck'; NeedData = $false; DataFromRepo = $false; Optional = $true },
    @{ Rel = 'tests/extra_source_and_tests/3d_examples/test_3d_fzg_typec_piv_relax'; NeedData = $false; DataFromRepo = $false; Optional = $true },
    @{ Rel = 'tests/extra_source_and_tests/2d_examples/test_2d_ophelie_natural_convection_validation'; NeedData = $false; DataFromRepo = $false; Optional = $true },
    @{ Rel = 'tests/extra_source_and_tests/2d_examples/test_2d_ophelie_verify_interior_viscous_spatial_order'; NeedData = $false; DataFromRepo = $false; Optional = $true },
    @{ Rel = 'tests/extra_source_and_tests/2d_examples/test_2d_ophelie_verify_interior_heat_spatial_order'; NeedData = $false; DataFromRepo = $false; Optional = $true },
    @{ Rel = 'tests/extra_source_and_tests/2d_examples/test_2d_ophelie_zheng_fig12_cht'; NeedData = $false; DataFromRepo = $false; Optional = $true },
    @{ Rel = 'tests/extra_source_and_tests/team7_aphi_ck/3d_examples/test_3d_aphi_ck_team7_native_geometry_bz_reference_probe'; NeedData = $false; DataFromRepo = $false; Optional = $true }
)

$seedPes = @($desktopExe)
if ($cadExe) { $seedPes += $cadExe }
foreach ($s in $solverSpecs) {
    $srcBin = Join-Path $SolverBuild ($s.Rel + '/bin')
    $optional = $false
    if ($s.ContainsKey('Optional')) { $optional = [bool]$s.Optional }
    if (-not (Test-Path $srcBin)) {
        if ($optional) {
            Write-Warning "Optional solver bin missing (skip): $srcBin"
            continue
        }
        throw "Solver bin missing: $srcBin"
    }
    $dstBin = Join-Path $stage ('runtime/' + $s.Rel + '/bin')
    Ensure-Dir $dstBin
    Get-ChildItem $srcBin -File | Where-Object {
        $_.Extension -in '.exe', '.dll' -or $_.Name -like '*.stl' -or $_.Name -like '*.STL'
    } | ForEach-Object {
        Copy-Item -LiteralPath $_.FullName -Destination (Join-Path $dstBin $_.Name) -Force
    }
    # Keep nested data used by --rotor-stl=./data/...
    $srcDataBeside = Join-Path $srcBin 'data'
    if (Test-Path $srcDataBeside) {
        Ensure-Dir (Join-Path $dstBin 'data')
        Copy-Item -Path (Join-Path $srcDataBeside '*') -Destination (Join-Path $dstBin 'data') -Recurse -Force
    }
    if ($s.NeedData) {
        $dstData = Join-Path $stage ('runtime/' + $s.Rel + '/data')
        Ensure-Dir $dstData
        $srcData = if ($s.DataFromRepo) {
            Join-Path $RepoRoot ($s.Rel + '/data')
        } else {
            Join-Path $SolverBuild ($s.Rel + '/data')
        }
        if (-not (Test-Path $srcData)) { throw "Geometry data missing: $srcData" }
        Copy-Item -Path (Join-Path $srcData '*') -Destination $dstData -Recurse -Force
    }
    Get-ChildItem $dstBin -Filter '*.exe' | ForEach-Object { $seedPes += $_.FullName }
}

# --- Shared runtime DLLs into bin (PATH) ---
$binDir = Join-Path $stage 'bin'
$searchDirs = @(
    $VcpkgBin,
    $OneApiBin,
    (Join-Path $SolverBuild 'tests\extra_source_and_tests\3d_examples\test_3d_ophelie_client_stirring_f1_heated_elastic\bin'),
    (Join-Path $SolverBuild 'tests\extra_source_and_tests\3d_examples\test_3d_ophelie_french_natural_convection_frozen_q\bin')
)

# Broad Qt/VTK sets (transitive VTK deps are many)
Copy-Matching $VcpkgBin $binDir @(
    'Qt6Core.dll', 'Qt6Gui.dll', 'Qt6Widgets.dll', 'Qt6OpenGL.dll', 'Qt6OpenGLWidgets.dll',
    'Qt6Network.dll', 'Qt6Svg.dll', 'pcre2-16.dll', 'zlib1.dll', 'zstd.dll', 'double-conversion.dll',
    'harfbuzz.dll', 'freetype.dll', 'libpng16.dll', 'brotlidec.dll', 'brotlicommon.dll',
    'bz2.dll', 'jpeg62.dll', 'libcrypto-3-x64.dll', 'libssl-3-x64.dll', 'icuuc*.dll', 'icudt*.dll', 'icuin*.dll'
)
Copy-Matching $VcpkgBin $binDir @('vtk*.dll', 'vtksys-*.dll')
Copy-Matching $VcpkgBin $binDir @(
    'SimTKcommon.dll', 'SimTKmath.dll', 'tbb12.dll', 'tbbmalloc.dll', 'fmt.dll',
    'boost_program_options-vc143-mt-x64-1_88.dll',
    'openblas.dll', 'liblapack.dll', 'libgfortran-5.dll', 'libgcc_s_seh-1.dll',
    'libquadmath-0.dll', 'libwinpthread-1.dll'
)
# OCCT for STEP/IGES import tool
Copy-Matching $VcpkgBin $binDir @(
    'TKernel.dll', 'TKMath.dll', 'TKG2d.dll', 'TKG3d.dll', 'TKGeomBase.dll', 'TKBRep.dll',
    'TKGeomAlgo.dll', 'TKTopAlgo.dll', 'TKPrim.dll', 'TKBO.dll', 'TKBool.dll', 'TKShHealing.dll',
    'TKMesh.dll', 'TKXSBase.dll', 'TKDE.dll', 'TKDESTEP.dll', 'TKDEIGES.dll', 'TKDESTL.dll',
    'TKLCAF.dll', 'TKCDF.dll', 'TKCAF.dll', 'TKV3d.dll', 'TKService.dll', 'TKHLR.dll',
    'freetype.dll'
)

# oneAPI / SYCL CPU
Copy-Matching $OneApiBin $binDir @(
    'libmmd.dll', 'svml_dispmd.dll', 'libircmd.dll', 'libirngmd.dll', 'libiomp5md.dll',
    'sycl8.dll', 'ur_win_proxy_loader.dll', 'ur_loader.dll', 'ur_adapter_opencl.dll',
    'OpenCL.dll', 'libhwloc-15.dll', 'libocl_svml_*.dll'
)

$dumpbin = Resolve-Dumpbin
$extra = @(
    'libmmd.dll', 'svml_dispmd.dll', 'sycl8.dll', 'ur_win_proxy_loader.dll', 'ur_loader.dll',
    'ur_adapter_opencl.dll', 'OpenCL.dll', 'libhwloc-15.dll'
)
$nCopied = Copy-ClosureDills -Dumpbin $dumpbin -SeedPes $seedPes -SearchDirs ($searchDirs + @($binDir)) -DstDir $binDir -ExtraNames $extra
Write-Host "Dependency closure copied additional DLL refs (pass tracked): $nCopied"

# Qt plugins
$pluginSrc = Join-Path $VcpkgRoot 'Qt6\plugins'
$pluginDst = Join-Path $binDir 'plugins'
foreach ($sub in @('platforms', 'styles', 'imageformats', 'iconengines', 'tls')) {
    $s = Join-Path $pluginSrc $sub
    if (Test-Path $s) {
        $d = Join-Path $pluginDst $sub
        Ensure-Dir $d
        Copy-Item -Path (Join-Path $s '*') -Destination $d -Force
    }
}

# --- Examples (strip hard-coded build_root_hint) ---
foreach ($ex in @('natural-convection', 'mechanical-stirring')) {
    $srcEx = Join-Path $WindowsSoftwareRoot "examples\$ex"
    $dstEx = Join-Path $stage "examples\$ex"
    Ensure-Dir $dstEx
    $caseSrc = Join-Path $srcEx 'case.json'
    $json = Get-Content -LiteralPath $caseSrc -Raw -Encoding UTF8 | ConvertFrom-Json
    if ($null -ne $json.solver) {
        if ($json.solver.PSObject.Properties.Name -contains 'build_root_hint') {
            $json.solver.PSObject.Properties.Remove('build_root_hint')
        }
    }
    $outJson = $json | ConvertTo-Json -Depth 30
    # PowerShell ConvertTo-Json may escape unicode; write UTF-8 without BOM
    [System.IO.File]::WriteAllText((Join-Path $dstEx 'case.json'), $outJson, [System.Text.UTF8Encoding]::new($false))
}

# --- Validation cases (专项算例；整树含 frozen_baseline，与 Linux 甲方认可状态对齐) ---
$valSrcRoot = Join-Path $WindowsSoftwareRoot 'examples\validation'
if (-not (Test-Path $valSrcRoot)) {
    $valSrcRoot = Join-Path $RepoRoot 'docs\ophelie\software\linux_src\examples\validation'
}
if (Test-Path $valSrcRoot) {
    $dstValRoot = Join-Path $stage 'examples\validation'
    Ensure-Dir $dstValRoot
    Copy-Item -Path (Join-Path $valSrcRoot '*') -Destination $dstValRoot -Recurse -Force
    Write-Host ("Bundled validation tree from: {0}" -f $valSrcRoot)
} else {
    Write-Warning "validation examples missing: $valSrcRoot"
}

# --- Secondary-dev CLI + client templates (对齐 Linux coldcrucible-solver) ---
$solverBat = Join-Path $WindowsSoftwareRoot 'bin\coldcrucible-solver.bat'
if (Test-Path $solverBat) {
    Copy-FileTo $solverBat $binDir
} else {
    Write-Warning "coldcrucible-solver.bat missing: $solverBat"
}
$linuxSrc = Join-Path $RepoRoot 'docs\ophelie\software\linux_src'
$shareRoot = Join-Path $stage 'share'
Ensure-Dir $shareRoot
$ccsSrc = Join-Path $linuxSrc 'coldcrucible_solver'
if (Test-Path $ccsSrc) {
    $ccsDst = Join-Path $shareRoot 'coldcrucible_solver'
    Ensure-Dir $ccsDst
    Copy-Item -Path (Join-Path $ccsSrc '*') -Destination $ccsDst -Recurse -Force
    Write-Host "Bundled share/coldcrucible_solver"
}
$tplSrc = Join-Path $WindowsSoftwareRoot 'client_templates'
if (-not (Test-Path $tplSrc)) { $tplSrc = Join-Path $linuxSrc 'client_templates' }
if (Test-Path $tplSrc) {
    $tplDst = Join-Path $shareRoot 'client_templates'
    Ensure-Dir $tplDst
    Copy-Item -Path (Join-Path $tplSrc '*') -Destination $tplDst -Recurse -Force
    # Also keep relative path expected by secondary_dev next to linux_src layout
    $tplBeside = Join-Path $stage 'client_templates'
    Ensure-Dir $tplBeside
    Copy-Item -Path (Join-Path $tplSrc '*') -Destination $tplBeside -Recurse -Force
    Write-Host "Bundled client_templates"
}

# Supporting scripts/refs used by validation post-compare (best-effort)
$valExtras = @(
    'tests\extra_source_and_tests\3d_examples\test_3d_fzg_typec_piv_ck\scripts\compare_pinion_piv.py',
    'tests\extra_source_and_tests\team7_aphi_ck\scripts\report_four_l2.py',
    'tests\extra_source_and_tests\team7_aphi_ck\3d_examples\reference_data\team7\TEAM7_Bz_A1_B1_reference_mT.csv',
    'tests\extra_source_and_tests\team7_aphi_ck\3d_examples\reference_data\team7\TEAM7_Bz_A2_B2_reference_mT.csv'
)
foreach ($rel in $valExtras) {
    $src = Join-Path $RepoRoot $rel
    if (Test-Path $src) {
        $dst = Join-Path $stage ('runtime\' + $rel)
        Ensure-Dir (Split-Path $dst -Parent)
        Copy-Item -LiteralPath $src -Destination $dst -Force
    }
}

# --- Launcher ---
$launcher = @"
@echo off
setlocal EnableExtensions
cd /d "%~dp0"

set "ROOT=%~dp0"
set "BIN=%ROOT%bin"
set "PATH=%BIN%;%PATH%"
set "QT_PLUGIN_PATH=%BIN%\plugins"
set "OPHELIE_BUILD_ROOT=%ROOT%runtime"
set "OPHELIE_BUILD=%ROOT%runtime"
set "OPHELIE_EXAMPLES_ROOT=%ROOT%examples"
set "OPHELIE_CAD_IMPORT=%BIN%\ophelie-cad-import.exe"
set "OPHELIE_SOLVER=%BIN%\coldcrucible-solver.bat"
set "OPHELIE_LINUX_SRC=%ROOT%share"
set "OPHELIE_REPO_ROOT=%ROOT%"
set "SPHINXSYS_SYCL_DEVICE=cpu"
set "ONEAPI_DEVICE_SELECTOR=opencl:cpu"
set "OPHELIE_DEFAULT_BACKEND=sycl_cpu"

if not exist "%BIN%\ophelie_desktop_qt.exe" (
  echo Missing bin\ophelie_desktop_qt.exe
  pause
  exit /b 1
)

start "" /D "%BIN%" "%BIN%\ophelie_desktop_qt.exe"
endlocal
"@
Set-Content -LiteralPath (Join-Path $stage '启动_OPHELIE.bat') -Value $launcher -Encoding ASCII

# --- README ---
$readme = @"
# OPHELIE 冷坩埚数值模拟统一计算软件（Windows CPU 试用包）

版本日期：$Stamp  
形态：免安装 zip（解压即用）

## 1. 启动

1. 解压本压缩包到任意英文或中文路径（建议路径不要过长）。
2. 双击根目录 **启动_OPHELIE.bat**。
3. 若提示缺少 `VCRUNTIME140.dll` / `MSVCP140.dll`，请先安装 Microsoft **VC++ 2015–2022 x64** 运行库：  
   https://learn.microsoft.com/cpp/windows/latest-supported-vc-redist

## 2. 快速试用

1. 顶部选择工况：**自然对流** 或 **机械搅拌**。
2. 或在 **专项算例** 下拉选择圆柱趋肤 / 冷坩埚搅拌 EM / FZG 等（参数只读）。
3. 左侧检查几何与参数（主工况默认已是交付口径短跑参数）。
4. 先 **生成粒子**（专项短案可跳过），再 **开始计算**。
5. 「计算」页可看时间步 / 监控 / 日志；「后处理」查看粒子结果。  
   可选：本机已安装 ParaView 时可一键打开。

## 3. 已知限制（试用版）

- 仅 **Windows x64 + Intel SYCL CPU**（不依赖独立 GPU 求解）。
- 专项算例 case.json 与对应二进制已打包（含 2D 方腔/Zheng/阶数、TEAM7、FZG relax/ck、圆柱趋肤、冷坩埚搅拌 EM）。部分长案仍建议 GPU；本包默认 SYCL CPU。
- 电磁加热 Phase A（φ-PCG）在 CPU 上可能需数分钟，其间物理时间可能暂不推进，属正常。
- 默认参数为开发/验收短跑，不代表生产长时程。
- 自然对流无固体列；搅拌才显示 solid_sub 等固体相关量。
- 本包为反馈试用版，界面与性能将按甲方意见继续优化。

## 4. 请反馈

试用时请尽量记录：

- Windows 版本与 CPU 型号  
- 能否启动界面、能否加载 STL  
- 自然对流 / 搅拌哪一步失败（生成粒子 / 求解 / 看结果）  
- 日志中的关键报错行  

## 5. 目录说明

- ``bin/`` 桌面程序、CAD 导入、coldcrucible-solver.bat 与运行库  
- ``examples/`` 主工况预设 + ``validation/`` 专项算例（含 FZG frozen_baseline）  
- ``share/`` 二次开发 CLI（coldcrucible_solver）与 client_templates  
- ``runtime/`` 求解器与几何数据、运行输出  

## 6. 二次开发 / 断点续算（与 Linux 甲方认可版对齐）

- 界面「二次开发」：导出/导入 user_buoyancy.h、user_solid.h 并重编求解器。  
- 断点：勾选「写入断点」；「选择已有断点」填续算步号；Reload ≠ Restart。  
- 需要本机已安装 Python3（PATH 中可调用 ``python``），用于 coldcrucible-solver。  
"@
[System.IO.File]::WriteAllText((Join-Path $stage 'README_快速使用.md'), $readme, [System.Text.UTF8Encoding]::new($false))

# --- Zip ---
if (Test-Path $zipPath) { Remove-Item -LiteralPath $zipPath -Force }
Write-Host "Compressing $zipPath ..."
Compress-Archive -Path $stage -DestinationPath $zipPath -CompressionLevel Optimal

$stageSize = (Get-ChildItem $stage -Recurse -File | Measure-Object -Property Length -Sum).Sum
$zipSize = (Get-Item $zipPath).Length
Write-Host ("STAGE_BYTES={0} ({1:N1} MB)" -f $stageSize, ($stageSize / 1MB))
Write-Host ("ZIP_PATH={0}" -f $zipPath)
Write-Host ("ZIP_BYTES={0} ({1:N1} MB)" -f $zipSize, ($zipSize / 1MB))
Write-Host 'DONE'
