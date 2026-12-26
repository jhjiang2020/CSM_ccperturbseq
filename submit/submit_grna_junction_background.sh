#!/bin/bash
#$ -N csm_junc_bg
#$ -q broad
#$ -l os=RedHat8,h_vmem=4G,h_rt=1:00:00
#$ -binding linear:1
#$ -t 1-4
#$ -tc 4
#$ -j y
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
: "${PROJECT_ROOT:?Set PROJECT_ROOT}"
: "${RUN_DIR:?Set RUN_DIR}"
: "${SGE_TASK_ID:?Run as a four-task array}"
libraries=(C1 C2 T1 T2)
library="${libraries[$((SGE_TASK_ID - 1))]}"
trap 'status=$?; if (( status != 0 )); then printf "exit=%s\n" "$status" > "${RUN_DIR}/_BACKGROUND_FAILED.${SGE_TASK_ID}"; fi' EXIT
eval "$("${HOME}/my-conda/condabin/conda" shell.bash hook)"
conda activate splitpipe
cd "${PROJECT_ROOT}"
python -B scripts/qc_grna_junction_background.py --config "${PROJECT_ROOT}/config.yaml" \
    --run "${RUN_DIR}" --library "${library}"
