#!/usr/bin/env bash
# Run (or resume) every MPB simulation behind data/, four processes at a time.
# Every script skips results already saved, so this is safe to re-run after an
# interruption. Each job logs to logs/<script>[_<settings>].log.
# Usage (Linux / WSL, in the Meep env):  bash scripts/run_all.sh
set -uo pipefail
cd "$(dirname "$0")/.."
job() { bash scripts/launch.sh "$@" || echo "FAILED: $*"; }

{ job scripts/sweep_width.py; job scripts/mode_profiles.py; job scripts/validate_slab.py; } &
{ job SIPH_RES=192 SIPH_ANGLES=70,77.5,90 scripts/sweep_sidewall.py; job scripts/sweep_sidewall.py;
  job scripts/convergence.py; job scripts/sweep_wavelength.py; } &
job SIPH_ANGLES=90 scripts/sweep_gap.py &
job SIPH_ANGLES=70 scripts/sweep_gap.py &
wait
echo "all simulations finished: $(date)"
