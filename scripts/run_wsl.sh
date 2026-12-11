#!/usr/bin/env bash
# Run a script from this repo inside the Meep conda env (Linux / WSL).
# Usage: scripts/run_wsl.sh scripts/sweep_sidewall.py
# Extra settings can be passed as VAR=value arguments before the script:
#        scripts/run_wsl.sh SIPH_RES=192 SIPH_ANGLES=70,77.5,90 scripts/sweep_sidewall.py
set -euo pipefail
cd "$(dirname "$0")/.."
while [[ $# -gt 0 && "$1" == *=* ]]; do export "$1"; shift; done
PY="${MEEP_PYTHON:-$HOME/miniforge3/envs/meep_env/bin/python}"
PYTHONPATH=src exec "$PY" "$@"
