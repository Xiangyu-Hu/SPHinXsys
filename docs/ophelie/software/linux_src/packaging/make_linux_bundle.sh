#!/usr/bin/env bash
# Build a relocatable (best-effort) Linux review bundle. GUI still needs a display to launch.
set -euo pipefail
LINUX_SRC="$(cd "$(dirname "$0")/.." && pwd)"
# Walk up to SPHinXsys repo root (directory with CMakeLists.txt + tests + src)
ROOT="$LINUX_SRC"
while [[ "$ROOT" != "/" ]]; do
  if [[ -f "$ROOT/CMakeLists.txt" && -d "$ROOT/tests" && -d "$ROOT/src" ]]; then
    break
  fi
  ROOT="$(dirname "$ROOT")"
done
VER="${OPHELIE_BUNDLE_VERSION:-0.2.1-doc248}"
SHA="$(git -C "$ROOT" rev-parse --short HEAD 2>/dev/null || echo unknown)"
OUT="${1:-$LINUX_SRC/dist/ophelie-linux-${VER}-${SHA}}"
STAGE="$OUT"
rm -rf "$STAGE"
mkdir -p "$STAGE"/{bin,examples,docs,share,solver,lib}

# Prefer explicit OPHELIE_BUILD (this host keeps solver artifacts under SPHinXsys/build).
BUILD_ROOT="${OPHELIE_BUILD:-}"
if [[ -z "$BUILD_ROOT" ]]; then
  if [[ -d "$ROOT/build/tests/extra_source_and_tests/3d_examples" ]]; then
    BUILD_ROOT="$ROOT/build"
  elif [[ -d /home/ubuntu/SPHinXsys/build/tests/extra_source_and_tests/3d_examples ]]; then
    BUILD_ROOT="/home/ubuntu/SPHinXsys/build"
  else
    BUILD_ROOT="$ROOT/build"
  fi
fi

# Never ship developer QSettings / passwords (~/.config/OPHELIE is outside this tree).
cp -a "$LINUX_SRC/coldcrucible_solver" "$STAGE/share/"
# Drop caches / local junk from python module copy
rm -rf "$STAGE/share/coldcrucible_solver/__pycache__" \
       "$STAGE/share/coldcrucible_solver"/*/__pycache__ 2>/dev/null || true
# Make launcher resolve package-local python module
cat > "$STAGE/bin/coldcrucible-solver" <<'EOF'
#!/usr/bin/env bash
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT="$(cd "$HERE/.." && pwd)"
# shellcheck disable=SC1091
source "$HERE/env.sh"
exec python3 -m coldcrucible_solver "$@"
EOF
chmod +x "$STAGE/bin/coldcrucible-solver"

GUI_BIN=""
if [[ -x "$LINUX_SRC/desktop/build/ophelie_desktop" ]]; then
  GUI_BIN="$LINUX_SRC/desktop/build/ophelie_desktop"
elif [[ -x "$LINUX_SRC/bin/ophelie_desktop" ]]; then
  GUI_BIN="$LINUX_SRC/bin/ophelie_desktop"
fi
if [[ -n "$GUI_BIN" ]]; then
  cp -a "$GUI_BIN" "$STAGE/bin/ophelie_desktop"
fi

# Examples (copy, resolve symlinks for STL so bundle is self-contained)
for ex in natural-convection mechanical-stirring; do
  src="$LINUX_SRC/examples/$ex"
  dst="$STAGE/examples/$ex"
  mkdir -p "$dst/assets"
  cp -a "$src/case.json" "$dst/"
  if [[ -d "$src/assets" ]]; then
    for f in "$src/assets"/*; do
      [[ -e "$f" ]] || continue
      cp -aL "$f" "$dst/assets/" 2>/dev/null || cp -a "$f" "$dst/assets/"
    done
  fi
done

# Solver binaries (from OPHELIE_BUILD / detected build tree)
mkdir -p "$STAGE/solver"
B="$BUILD_ROOT/tests/extra_source_and_tests/3d_examples"
echo "Using BUILD_ROOT=$BUILD_ROOT"
copy_bin() {
  local name="$1" rel="$2"
  local p="$B/$rel/bin/$name"
  if [[ -x "$p" ]]; then
    mkdir -p "$STAGE/solver/$name"
    cp -a "$p" "$STAGE/solver/$name/"
    # data dir if any (paddle STL etc.) — skip huge output/reload/workdir junk
    if [[ -d "$B/$rel/bin/data" ]]; then
      cp -a "$B/$rel/bin/data" "$STAGE/solver/$name/"
    fi
    echo "  + solver/$name"
  else
    echo "  ! missing $p" >&2
  fi
}
copy_bin test_3d_ophelie_client_nc_glass_relax test_3d_ophelie_client_nc_glass_relax
copy_bin test_3d_ophelie_french_natural_convection_frozen_q test_3d_ophelie_french_natural_convection_frozen_q
copy_bin test_3d_ophelie_client_stirring_glass_relax test_3d_ophelie_client_stirring_glass_relax
# Doc248 product default: prescribed rigid paddle
copy_bin test_3d_ophelie_client_stirring_rigid_heated test_3d_ophelie_client_stirring_rigid_heated
# Elastic options (advanced; not product default)
copy_bin test_3d_ophelie_client_stirring_f0_elastic_fsi test_3d_ophelie_client_stirring_f0_elastic_fsi
copy_bin test_3d_ophelie_client_stirring_f1_heated_elastic test_3d_ophelie_client_stirring_f1_heated_elastic

# Doc248 seed CSVs (paths in case.json are relative to OPHELIE_REPO_ROOT)
REF_SRC="$ROOT/docs/ophelie/reference"
if [[ -d "$REF_SRC" ]]; then
  mkdir -p "$STAGE/docs/ophelie/reference"
  for rel in \
    "doc248_client_cases/configs/client_nc_gpt_H230_T_rz.csv" \
    "doc248_client_cases/configs/client_nc_gpt_H230.meta.json" \
    "standard_data/doc248_seeds/SEED_CLIENT_STIR_Fig8a_T_rz.csv" \
    "standard_data/doc248_seeds/SEED_CLIENT_STIR_Fig8a_T.meta.json" \
    "standard_data/doc248_seeds/SEED_CLIENT_STIR_Fig10_Q_rz.csv" \
    "standard_data/doc248_seeds/SEED_CLIENT_STIR_Fig10_Q.meta.json"
  do
    src="$REF_SRC/$rel"
    if [[ -f "$src" ]]; then
      mkdir -p "$STAGE/docs/ophelie/reference/$(dirname "$rel")"
      cp -a "$src" "$STAGE/docs/ophelie/reference/$rel"
      echo "  + docs/ophelie/reference/$rel"
    else
      echo "  ! missing seed $src" >&2
    fi
  done
fi

# Bundle redistributable oneAPI/SYCL libs (NOT libcuda — that comes from NVIDIA driver).
ONEAPI_LIB="${ONEAPI_ROOT:-/opt/intel/oneapi}/compiler/2025.2/lib"
copy_lib() {
  local f="$1"
  [[ -e "$f" ]] || return 0
  cp -a "$f" "$STAGE/lib/"
  # also copy soname symlink targets if this is a symlink name only
  if [[ -L "$f" ]]; then
    local real
    real="$(readlink -f "$f")"
    [[ -e "$real" ]] && cp -a "$real" "$STAGE/lib/" || true
  fi
}
if [[ -d "$ONEAPI_LIB" ]]; then
  for f in \
    "$ONEAPI_LIB"/libsycl.so* \
    "$ONEAPI_LIB"/libur_loader.so* \
    "$ONEAPI_LIB"/libur_adapter_cuda.so* \
    "$ONEAPI_LIB"/libimf.so \
    "$ONEAPI_LIB"/libsvml.so \
    "$ONEAPI_LIB"/libirng.so \
    "$ONEAPI_LIB"/libintlc.so*
  do
    copy_lib "$f"
  done
fi
# TBB often required by SYCL runtime
TBB_LIB="$(ls -d /opt/intel/oneapi/tbb/*/lib/intel64/gcc4.8 2>/dev/null | tail -1 || true)"
if [[ -n "${TBB_LIB}" ]]; then
  copy_lib "$TBB_LIB/libtbb.so.12"
  copy_lib "$TBB_LIB/libtbbmalloc.so.2"
fi
# Qt5 + VTK (+ xcb plugin) from packaging list if present
QT_VTK_LIST="$LINUX_SRC/packaging/deps/qt_vtk_libs.txt"
if [[ -f "$QT_VTK_LIST" ]]; then
  mkdir -p "$STAGE/plugins/platforms"
  while IFS= read -r libpath; do
    [[ -z "$libpath" || ! -e "$libpath" ]] && continue
    base="$(basename "$libpath")"
    if [[ "$libpath" == *"/qt5/plugins/"* ]]; then
      cp -a "$libpath" "$STAGE/plugins/platforms/"
    else
      copy_lib "$libpath"
    fi
  done < "$QT_VTK_LIST"
fi

# Record what was shipped
(
  echo "bundled_libs:"
  ls -1 "$STAGE/lib" | sed 's/^/  - /'
  echo "qt_plugins:"
  ls -1 "$STAGE/plugins/platforms" 2>/dev/null | sed 's/^/  - /' || true
  echo "excluded_by_policy:"
  echo "  - libcuda.so.1 (NVIDIA driver on target)"
) > "$STAGE/docs/BUNDLED_LIBS.txt"
cp -a "$LINUX_SRC/packaging/deps/ldd_snapshot.txt" "$STAGE/docs/" 2>/dev/null || true
cp -a "$LINUX_SRC/packaging/deps/RUNTIME_POLICY.txt" "$STAGE/docs/" 2>/dev/null || true
cp -a "$LINUX_SRC/packaging/deps/qt_vtk_libs.txt" "$STAGE/docs/" 2>/dev/null || true

cat > "$STAGE/bin/env.sh" <<EOF
# Source before running. Prefers bundled lib/ over developer oneAPI install.
export OPHELIE_BUNDLE_ROOT="\$(cd "\$(dirname "\${BASH_SOURCE[0]}")/.." && pwd)"
export OPHELIE_REPO_ROOT="\$OPHELIE_BUNDLE_ROOT"
export OPHELIE_LINUX_SRC="\$OPHELIE_BUNDLE_ROOT"
export OPHELIE_EXAMPLES_ROOT="\$OPHELIE_BUNDLE_ROOT/examples"
export PATH="\$OPHELIE_BUNDLE_ROOT/bin:\$PATH"
export PYTHONPATH="\$OPHELIE_BUNDLE_ROOT/share\${PYTHONPATH:+:\$PYTHONPATH}"
export LD_LIBRARY_PATH="\$OPHELIE_BUNDLE_ROOT/lib\${LD_LIBRARY_PATH:+:\$LD_LIBRARY_PATH}"
export QT_PLUGIN_PATH="\$OPHELIE_BUNDLE_ROOT/plugins\${QT_PLUGIN_PATH:+:\$QT_PLUGIN_PATH}"
export QT_QPA_PLATFORM_PLUGIN_PATH="\$OPHELIE_BUNDLE_ROOT/plugins/platforms"
# Do NOT override system libcuda; driver must be installed on target.
export ONEAPI_DEVICE_SELECTOR="\${ONEAPI_DEVICE_SELECTOR:-cuda:gpu}"
# Clear any developer absolute OPHELIE_BUILD so packaged OPHELIE_BIN_* wins.
unset OPHELIE_BUILD || true
export OPHELIE_BIN_NC_RELAX="\$OPHELIE_BUNDLE_ROOT/solver/test_3d_ophelie_client_nc_glass_relax/test_3d_ophelie_client_nc_glass_relax"
export OPHELIE_BIN_NC_RUN="\$OPHELIE_BUNDLE_ROOT/solver/test_3d_ophelie_french_natural_convection_frozen_q/test_3d_ophelie_french_natural_convection_frozen_q"
export OPHELIE_BIN_STIR_RELAX="\$OPHELIE_BUNDLE_ROOT/solver/test_3d_ophelie_client_stirring_glass_relax/test_3d_ophelie_client_stirring_glass_relax"
export OPHELIE_BIN_STIR_RIGID="\$OPHELIE_BUNDLE_ROOT/solver/test_3d_ophelie_client_stirring_rigid_heated/test_3d_ophelie_client_stirring_rigid_heated"
export OPHELIE_BIN_STIR_F0="\$OPHELIE_BUNDLE_ROOT/solver/test_3d_ophelie_client_stirring_f0_elastic_fsi/test_3d_ophelie_client_stirring_f0_elastic_fsi"
export OPHELIE_BIN_STIR_F1="\$OPHELIE_BUNDLE_ROOT/solver/test_3d_ophelie_client_stirring_f1_heated_elastic/test_3d_ophelie_client_stirring_f1_heated_elastic"
export OPHELIE_SOLVER="\$OPHELIE_BUNDLE_ROOT/bin/coldcrucible-solver"
EOF

# GUI launcher wrapper that loads env
cat > "$STAGE/bin/ophelie-desktop.sh" <<'EOF'
#!/usr/bin/env bash
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck disable=SC1091
source "$HERE/env.sh"
if [[ -z "${DISPLAY:-}${WAYLAND_DISPLAY:-}" ]]; then
  echo "需要图形桌面（DISPLAY/WAYLAND）。请在目标机本地终端启动，不要只用 SSH。"
  exit 2
fi
exec "$HERE/ophelie_desktop" "$@"
EOF
chmod +x "$STAGE/bin/ophelie-desktop.sh"

# Top-level entry for “unzip and run”
cat > "$STAGE/启动OPHELIE.sh" <<'EOF'
#!/usr/bin/env bash
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
exec "$HERE/bin/ophelie-desktop.sh" "$@"
EOF
chmod +x "$STAGE/启动OPHELIE.sh"

cat > "$STAGE/docs/QUICKSTART_zh.txt" <<EOF
OPHELIE Linux 甲方预览包（$VER / git $SHA）

一、解压即用
  tar xf ophelie-linux-*.tar.gz
  cd ophelie-linux-*
  ./启动OPHELIE.sh
  # 或：./bin/ophelie-desktop.sh

二、软件内两个默认算例（Doc248）
  - 甲方自然对流：周期 EM + 18 kW 目标吸收（ASSUMED）
  - 甲方搅拌：默认刚体桨 + 15 kW 目标体积热；可改选弹性（高级，短窗）
  - 默认模拟时长 10 s 为烟测；长跑请在界面加大「模拟时长」

三、密码
  访问密码只存在「当前用户」本机配置（~/.config/OPHELIE/），不会打进本压缩包。
  甲方电脑首次启动：若未设置密码，直接进入；可在「高级」自行设置。

四、目录约定
  - 本包目录建议只读：bin、lib、solver、examples 模板
  - 计算项目/结果请放到可写目录（界面可设「计算结果目录」）
  - 不要把结果写回安装包内部

五、CLI（可选）
  source bin/env.sh
  coldcrucible-solver info --json
  coldcrucible-solver selfcheck
  coldcrucible-solver validate --config examples/natural-convection/case.json
  coldcrucible-solver validate --config examples/mechanical-stirring/case.json

六、目标机要求
  - Ubuntu 类 Linux + 图形桌面
  - NVIDIA 驱动（提供 libcuda.so.1；GPU 计算）
  - 包内已带 Qt5/VTK/SYCL 运行库（见 docs/BUNDLED_LIBS.txt）

七、已知限制（预览）
  - 勿标文献 PASS；功率为工程 ASSUMED
  - 30 kW 为电源输入口径；NC 18 kW / 搅拌 15 kW 为目标吸收/热
  - 弹性桨勿作生产长跑默认
  - 高级「前处理松弛 VTP 间隔」只影响生成粒子，结果帧看「后处理帧间隔」（秒）
EOF

cat > "$STAGE/VERSION.txt" <<EOF
product: OPHELIE Cold Crucible Desktop (Linux)
bundle_version: $VER
git_sha: $SHA
build_host_note: solver binaries from OPHELIE_BUILD=$BUILD_ROOT
packaged_utc: $(date -u +%Y-%m-%dT%H:%M:%SZ)
password_policy: never bundled; uses per-user QSettings org=OPHELIE app=ColdCrucibleDesktop
EOF

cp -a "$ROOT/docs/ophelie/software/ENVIRONMENT_AND_BASELINE.md" "$STAGE/docs/" 2>/dev/null || true
cp -a "$ROOT/docs/ophelie/software/OPHELIE_PHYSICS_SOLVER_CASE_CHANGELOG_2026-11-24.md" "$STAGE/docs/" 2>/dev/null || true

# acceptance snapshot
if [[ -x "$STAGE/bin/coldcrucible-solver" ]]; then
  ( cd "$STAGE" && source bin/env.sh >/dev/null && coldcrucible-solver selfcheck > "$STAGE/docs/selfcheck.json" || true )
fi

# Sanity: developer password *hash value* must not appear in bundle.
# (Binary may still contain the QSettings key name "security/password_sha256" — that is OK.)
if [[ -f "${HOME}/.config/OPHELIE/ColdCrucibleDesktop.conf" ]]; then
  dev_hash="$(awk -F= '/^password_sha256=/{print $2; exit}' "${HOME}/.config/OPHELIE/ColdCrucibleDesktop.conf" || true)"
  if [[ -n "${dev_hash}" ]] && grep -R --binary-files=without-match -F "$dev_hash" "$STAGE" >/dev/null 2>&1; then
    echo "FATAL: developer password hash leaked into bundle" >&2
    exit 3
  fi
fi
if [[ -e "$STAGE/docs" ]] && find "$STAGE" -name 'ColdCrucibleDesktop.conf' | grep -q .; then
  echo "FATAL: QSettings conf file shipped in bundle" >&2
  exit 3
fi

echo "Bundle written to: $STAGE"
du -sh "$STAGE"
ls "$STAGE/lib" | wc -l | awk '{print "bundled_lib_files:", $1}'
ls "$STAGE/solver" | awk '{print "solver:", $0}'
