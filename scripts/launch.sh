#!/usr/bin/env bash
# Run a sweep with output logged to logs/<script>[_<settings>].log.
# Sweeps resume from their CSV, so an interrupted run can simply be relaunched.
# Usage: scripts/launch.sh [VAR=value ...] scripts/sweep_width.py
# On Windows/WSL, start it as its own process so it outlives the calling terminal:
#   Start-Process wsl -ArgumentList '-d Ubuntu --cd "<repo path>" bash scripts/launch.sh scripts/sweep_width.py' -WindowStyle Hidden
set -euo pipefail
cd "$(dirname "$0")/.."
mkdir -p logs
name=""
for arg in "$@"; do
  if [[ "$arg" == *.py ]]; then name="$(basename "$arg" .py)$name";
  elif [[ "$arg" == *=* ]]; then name="${name}_${arg//[^A-Za-z0-9]/}"; fi
done
exec bash scripts/run_wsl.sh "$@" > "logs/${name:-run}.log" 2>&1 < /dev/null
