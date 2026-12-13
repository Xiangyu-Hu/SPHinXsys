# Apply Windows port patches onto a clean upstream src/ (local build only).
# Does not commit. Re-run after git checkout of the two headers if needed.
$ErrorActionPreference = "Stop"
$Root = Resolve-Path (Join-Path $PSScriptRoot "..\..\..\..\..")
Set-Location $Root
$Dir = Join-Path $Root "tests\extra_source_and_tests\extra_src\shared\windows_port"
$Patches = @(
    "implementation_sycl.h.windows-local.patch",
    "multi_polygon_shape.h.windows-local.patch"
)
foreach ($p in $Patches) {
    $path = Join-Path $Dir $p
    Write-Host "Applying $p ..."
    git apply --check $path
    git apply $path
}
Write-Host "Done. Keep these changes local to the Windows build tree; do not commit src/."
