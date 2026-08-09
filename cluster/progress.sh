#!/bin/bash
set -uo pipefail
cd "${SLURM_SUBMIT_DIR:-$(dirname "$0")}"
REPS="${SIM_N_REPS:-1000}"; CHUNK="${SIM_CHUNK:-20}"
NCELLS=16; NCHUNKS=$(( (REPS + CHUNK - 1) / CHUNK )); EXP=$(( NCELLS * NCHUNKS ))
DONE=$(ls output/sim/*.rds 2>/dev/null | wc -l)
echo "regmode: $DONE / $EXP chunks done"
if [ "$DONE" -lt "$EXP" ]; then
  echo "missing task ids (resubmit these):"
  for t in $(seq 1 $EXP); do
    ci=$(( (t-1) / NCHUNKS + 1 )); ch=$(( (t-1) % NCHUNKS + 1 ))
    id=$(printf "c%02d" $ci)
    [ -f "output/sim/${id}_chunk$(printf %03d $ch).rds" ] || printf "%d " "$t"
  done; echo
fi
