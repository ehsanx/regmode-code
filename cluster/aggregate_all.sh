#!/bin/bash
set -uo pipefail
cd "${SLURM_SUBMIT_DIR:-$(dirname "$0")}"
PKG="$PWD"
command -v module >/dev/null 2>&1 && { module load gcc/9.4.0 r/4.4.0; export R_LIBS="${R_LIBS:-$HOME/R/library/}"; }
export REGMODE_ENGINE="$PKG/engine"
export REGMODE_OUT="$PKG/output/sim"
export REGMODE_RESULTS="$PKG/output/results"
Rscript "$PKG/engine/arc_runs/R_regmode/aggregate.R"
echo "summary + figure in output/results/ -- download the whole output/ folder."
