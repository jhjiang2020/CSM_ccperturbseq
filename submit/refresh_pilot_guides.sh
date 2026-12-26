#!/bin/bash
#$ -N refresh_pilot_guides
#$ -q broad
#$ -hard
#$ -l os=RedHat8,h_vmem=24G,h_rt=8:00:00
#$ -binding linear:1
#$ -R yes
#$ -t 1-4
#$ -j y
set -euo pipefail
: "${PROJECT_ROOT:?}" "${REFRESH_OUT:?}"
eval "$("${HOME}/my-conda/condabin/conda" shell.bash hook)"
conda activate splitpipe
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
cd "$PROJECT_ROOT"
libs=(C1 C2 T1 T2)
lib="${libs[$SGE_TASK_ID-1]}"
trap 'status=$?; if ((status)); then echo "$status" > "$REFRESH_OUT/jobs/_FAILED.${JOB_ID}.${SGE_TASK_ID}"; fi' EXIT
python -B scripts/refresh_pilot_guides.py --library "$lib" --out "$REFRESH_OUT"
