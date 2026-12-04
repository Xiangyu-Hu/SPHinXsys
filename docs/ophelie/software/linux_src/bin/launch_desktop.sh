#!/usr/bin/env bash
# Launch Qt/VTK desktop. Must run in a local Ubuntu graphical session (not bare SSH).
set -euo pipefail
LINUX_SRC="$(cd "$(dirname "$0")/.." && pwd)"
ROOT="$(cd "$LINUX_SRC/../../../.." && pwd)"
BIN="$LINUX_SRC/desktop/build/ophelie_desktop"
if [[ ! -x "$BIN" ]]; then
  BIN="$LINUX_SRC/bin/ophelie_desktop"
fi

if [[ ! -x "$BIN" ]]; then
  echo "missing GUI binary: $BIN"
  echo "build first: cmake -G Ninja -B $LINUX_SRC/desktop/build -S $LINUX_SRC/desktop && cmake --build $LINUX_SRC/desktop/build -j\$(nproc)"
  exit 1
fi

if [[ -z "${DISPLAY:-}${WAYLAND_DISPLAY:-}" ]]; then
  echo "ERROR: no DISPLAY/WAYLAND_DISPLAY."
  echo "在本机 Ubuntu 图形桌面打开终端再运行本脚本；Cursor SSH 终端通常没有图形显示。"
  echo "例: 本地终端 cd $ROOT && ./docs/ophelie/software/linux_src/bin/launch_desktop.sh"
  exit 2
fi

export OPHELIE_LINUX_SRC="${OPHELIE_LINUX_SRC:-$LINUX_SRC}"
export OPHELIE_SOLVER="${OPHELIE_SOLVER:-$LINUX_SRC/bin/coldcrucible-solver}"
# Prefer this worktree build (not a stale sibling checkout).
if [[ -z "${OPHELIE_BUILD:-}" ]]; then
  if [[ -d "$ROOT/build/tests/extra_source_and_tests" ]]; then
    export OPHELIE_BUILD="$ROOT/build"
  elif [[ -d /home/ubuntu/SPHinXsys/build/tests/extra_source_and_tests ]]; then
    export OPHELIE_BUILD="/home/ubuntu/SPHinXsys/build"
  else
    export OPHELIE_BUILD="$ROOT/build"
  fi
fi
export OPHELIE_ZHENG_BUILD="${OPHELIE_ZHENG_BUILD:-$ROOT/build_cpu_fsi2}"
export OPHELIE_REPO_ROOT="${OPHELIE_REPO_ROOT:-$ROOT}"
# Prefer GPU for solver child processes — do not fall back to CPU.
export ONEAPI_DEVICE_SELECTOR="${ONEAPI_DEVICE_SELECTOR:-cuda:gpu}"

# Ensure dock / launcher can resolve the app icon (Wayland needs .desktop + hicolor).
if [[ "${OPHELIE_SKIP_ICON_INSTALL:-0}" != "1" ]]; then
  "$LINUX_SRC/bin/install_desktop_icon.sh" >/dev/null 2>&1 || true
fi

# oneAPI for solver child; ignore if already set
if [[ -f /opt/intel/oneapi/setvars.sh && -z "${SETVARS_COMPLETED:-}" ]]; then
  # shellcheck disable=SC1091
  source /opt/intel/oneapi/setvars.sh --force
fi

echo "starting $BIN"
echo "  OPHELIE_BUILD=$OPHELIE_BUILD"
echo "  DISPLAY=${DISPLAY:-} WAYLAND=${WAYLAND_DISPLAY:-}"
# Desktop file name must match setDesktopFileName("ophelie-desktop") in main.cpp
export XDG_CURRENT_DESKTOP="${XDG_CURRENT_DESKTOP:-}"
exec "$BIN" "$@"
