#!/usr/bin/env bash
# Install what xflkit needs on Debian/Ubuntu, then self-check:
#   xfoil       - the XFoil solver (Ubuntu package)
#   xvfb        - virtual X display; XFoil refuses to run without one
#   xfonts-base - the X core fonts XFoil opens at start-up
#   numpy       - for the 3D (wing / plane) analysis
#   matplotlib  - optional, for --plot
# Safe to run repeatedly; it skips what is already installed.
set -euo pipefail

SUDO=""
if [ "$(id -u)" -ne 0 ]; then SUDO="sudo"; fi

need=()
command -v xfoil >/dev/null 2>&1 || need+=(xfoil)
command -v Xvfb >/dev/null 2>&1 || need+=(xvfb xauth)
dpkg -s xfonts-base >/dev/null 2>&1 || need+=(xfonts-base)

if [ "${#need[@]}" -gt 0 ]; then
  echo "installing: ${need[*]}"
  $SUDO apt-get update -qq
  DEBIAN_FRONTEND=noninteractive $SUDO apt-get install -y -qq "${need[@]}"
fi

if ! python3 -c "import numpy" >/dev/null 2>&1; then
  python3 -m pip install -q numpy || echo "warning: numpy not installed; wing / plane analysis is disabled"
fi

if ! python3 -c "import matplotlib" >/dev/null 2>&1; then
  python3 -m pip install -q matplotlib || echo "warning: matplotlib not installed; --plot is disabled"
fi

cd "$(dirname "$0")/.."
python3 -m xflkit check
