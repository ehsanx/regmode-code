#!/bin/bash
set -e
mkdir -p output/logs output/sim output/results
REPS="${SIM_N_REPS:-1000}"; CHUNK="${SIM_CHUNK:-1000}"; WALL="${WALLTIME:-06:00:00}"
NCELLS=16
NCHUNKS=$(( (REPS + CHUNK - 1) / CHUNK ))
NTASKS=$(( NCELLS * NCHUNKS ))
echo "regmode(main): $NCELLS cells x $NCHUNKS chunks = $NTASKS tasks (reps=$REPS, chunk=$CHUNK, cpus=32, walltime=$WALL)"
echo "  MEASURED core-6 SL library (mean,glm,glmnet,earth,ranger,BART) V=5, n=5735: ~381 s/rep (1 core)."
echo "  With mclapply over 32 cores, a full 1000-rep cell is ~ceil(1000/32)*381s ~= 3.4 h -> 6 h wall is safe."
echo "  Full design ~= 1600 core-hours. run.R logs each task's wall seconds; if a cell nears the wall,"
echo "  split it (SIM_CHUNK<REPS -> more tasks) or raise WALLTIME. Drop tmle.SL.dbarts2 from REGMODE_SL_LIB"
echo "  to cut ~2/3 of the cost (BART dominates) if the allocation is tight."
sbatch -J regmode --array=1-${NTASKS} --time=${WALL} \
       --export=ALL,SIM_N_REPS=${REPS},SIM_CHUNK=${CHUNK},REGMODE_SCEN=main job.slurm
echo "watch with:  squeue -u mekarim     |  then:  bash aggregate_all.sh"
