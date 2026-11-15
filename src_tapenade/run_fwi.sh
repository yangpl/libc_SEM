#!/usr/bin/env bash
# Shared elastic topographic experiment, with the complete Tapenade objective.
set -euo pipefail
src_tapenade_dir=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
export SEM_SOURCE="$src_tapenade_dir"
export SEM_BINARY="$src_tapenade_dir/sem2d"
export RUN_DIR="${RUN_DIR:-$src_tapenade_dir/results}"
exec bash "$src_tapenade_dir/../run_fwi/run.sh"
