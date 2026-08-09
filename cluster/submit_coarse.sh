#!/bin/bash
set -uo pipefail
cd "$(dirname "$0")"
module load gcc/9.4.0
module load r/4.4.0
export R_LIBS="${R_LIBS:-$HOME/R/library/}"
mkdir -p output/logs output/sim output/results

jid=$(sbatch --parsable array_coarse.slurm); echo "coarse array: $jid  (8 tasks, cpus=32)"

sbatch --dependency=afterok:${jid} --job-name=regmode_coarse_agg \
       --nodes=1 --ntasks=1 --cpus-per-task=1 --mem=16G --time=00:20:00 \
       --output=output/logs/agg_%j.out --error=output/logs/agg_%j.err \
       \
       --wrap "cd \$SLURM_SUBMIT_DIR; module load gcc/9.4.0 r/4.4.0; export R_LIBS=$HOME/R/library/ REGMODE_ENGINE=\$SLURM_SUBMIT_DIR/engine REGMODE_OUT=\$SLURM_SUBMIT_DIR/output/sim REGMODE_RESULTS=\$SLURM_SUBMIT_DIR/output/results; Rscript \$SLURM_SUBMIT_DIR/engine/arc_runs/R_regmode/aggregate.R"
echo "aggregate queued (afterok:${jid}). watch: squeue -u mekarim   then download output/"
