#!/usr/bin/env bash
# Install OPHELIE app icon + .desktop for Linux dock / launcher / Alt-Tab.
# Safe to re-run. Does not require root (uses ~/.local).
set -euo pipefail
LINUX_SRC="$(cd "$(dirname "$0")/.." && pwd)"
RES="$LINUX_SRC/desktop/resources"
PACK="$LINUX_SRC/packaging"
BIN_DIR="$LINUX_SRC/bin"
# Prefer build tree binary; fall back to packaged bin/
APP_BIN="$LINUX_SRC/desktop/build/ophelie_desktop"
if [[ ! -x "$APP_BIN" ]]; then
  APP_BIN="$BIN_DIR/ophelie_desktop"
fi
if [[ ! -x "$APP_BIN" ]]; then
  echo "missing ophelie_desktop binary" >&2
  exit 1
fi

ICON_BASE="${XDG_DATA_HOME:-$HOME/.local/share}/icons/hicolor"
APP_DIR="${XDG_DATA_HOME:-$HOME/.local/share}/applications"
WRAP_DIR="${XDG_DATA_HOME:-$HOME/.local/share}/ophelie"
mkdir -p "$APP_DIR" "$WRAP_DIR"
mkdir -p "$ICON_BASE"/{16x16,32x32,48x48,64x64,128x128,256x256,512x512,scalable}/apps

install_size() {
  local px="$1" src="$2"
  local dest="$ICON_BASE/${px}x${px}/apps/ophelie-desktop.png"
  if [[ -f "$src" ]]; then
    cp -f "$src" "$dest"
  fi
}

install_size 32  "$RES/ophelie_icon_32.png"
install_size 48  "$RES/ophelie_icon_48.png"
install_size 64  "$RES/ophelie_icon_64.png"
install_size 128 "$RES/ophelie_icon_128.png"
install_size 256 "$RES/ophelie_icon_256.png"
# hicolor also wants a large fallback
cp -f "$RES/ophelie_icon.png" "$ICON_BASE/512x512/apps/ophelie-desktop.png"
# Some DEs look for unsized /pixmaps
mkdir -p "${XDG_DATA_HOME:-$HOME/.local/share}/icons" "${XDG_DATA_HOME:-$HOME/.local/share}/pixmaps"
cp -f "$RES/ophelie_icon_128.png" "${XDG_DATA_HOME:-$HOME/.local/share}/pixmaps/ophelie-desktop.png"
cp -f "$RES/ophelie_icon_128.png" "${XDG_DATA_HOME:-$HOME/.local/share}/icons/ophelie-desktop.png"

# Wrapper so Exec=ophelie-desktop works from the menu without PATH hacks
WRAP="$WRAP_DIR/ophelie-desktop"
cat >"$WRAP" <<EOF
#!/usr/bin/env bash
exec "$LINUX_SRC/bin/launch_desktop.sh" "\$@"
EOF
chmod +x "$WRAP"
mkdir -p "$HOME/.local/bin"
ln -sfn "$WRAP" "$HOME/.local/bin/ophelie-desktop"

DESK="$APP_DIR/ophelie-desktop.desktop"
sed "s|^Exec=.*|Exec=$WRAP|" "$PACK/ophelie-desktop.desktop" >"$DESK"
chmod +x "$DESK"

if command -v update-desktop-database >/dev/null 2>&1; then
  update-desktop-database "$APP_DIR" >/dev/null 2>&1 || true
fi
if command -v gtk-update-icon-cache >/dev/null 2>&1; then
  gtk-update-icon-cache -f -t "$ICON_BASE" >/dev/null 2>&1 || true
fi

echo "已安装桌面图标:"
echo "  $DESK"
echo "  Icon theme: $ICON_BASE/*/apps/ophelie-desktop.png"
echo "  启动器: $HOME/.local/bin/ophelie-desktop"
echo "若任务栏仍无图标，注销重登或运行: gtk-update-icon-cache -f -t \"$ICON_BASE\""
