#!/bin/bash
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --mem=64G
#SBATCH --output=output/logs/%x_%A_%a.out
#SBATCH --error=output/logs/%x_%A_%a.err

set -uo pipefail
cd "$SLURM_SUBMIT_DIR"
PKG="$SLURM_SUBMIT_DIR"
mkdir -p output/logs output/sim output/results

module load gcc/9.4.0 r/4.4.0
export R_LIBS="${R_LIBS:-$HOME/R/library/}"

export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
       VECLIB_MAXIMUM_THREADS=1 NUMEXPR_NUM_THREADS=1

export REGMODE_ENGINE="$PKG/engine"
export REGMODE_DATA="$PKG/data/rhc.rds"
export REGMODE_OUT="$PKG/output/sim"
export REGMODE_RESULTS="$PKG/output/results"
export REGMODE_SCEN="${REGMODE_SCEN:-main}"
export SIM_N_REPS="${SIM_N_REPS:-1000}"
export SIM_CHUNK="${SIM_CHUNK:-1000}"       # one chunk/cell -> 16 tasks; reps parallelised over 32 cores
export REGMODE_SL_LIB="${REGMODE_SL_LIB:-SL.mean,SL.glm,SL.glmnet,SL.earth,SL.ranger,tmle.SL.dbarts2}"
export REGMODE_SL_V="${REGMODE_SL_V:-5}"

echo "[regmode] job $SLURM_JOB_ID task ${SLURM_ARRAY_TASK_ID:-NA} on $(hostname) $(date)"
Rscript "$PKG/engine/arc_runs/R_regmode/run.R"
