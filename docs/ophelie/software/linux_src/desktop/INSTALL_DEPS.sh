#!/usr/bin/env bash
# Requires sudo. System VTK9 on Ubuntu 24.04 uses Qt5 — install matching stack.
set -euo pipefail
sudo apt-get update
sudo apt-get install -y \
  qtbase5-dev qt5-qmake libqt5opengl5-dev \
  libvtk9-dev libvtk9-qt-dev \
  libopenmpi-dev \
  libgl1-mesa-dev libxkbcommon-dev \
  ninja-build cmake
echo "Done. Configure with Qt5 + system VTK:"
echo "  DESK=docs/ophelie/software/linux_src/desktop"
echo "  rm -rf \"\$DESK/build\""
echo "  cmake -G Ninja -B \"\$DESK/build\" -S \"\$DESK\" -DCMAKE_BUILD_TYPE=Release"
echo "  cmake --build \"\$DESK/build\" -j\"\$(nproc)\""
