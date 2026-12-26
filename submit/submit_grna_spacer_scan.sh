#!/bin/bash
#$ -N csm_spacer
#$ -q broad
#$ -l os=RedHat8,h_vmem=8G,h_rt=4:00:00
#$ -binding linear:1
#$ -t 1-4
#$ -tc 4
#$ -j y
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1
: "${PROJECT_ROOT:?Set PROJECT_ROOT}"
: "${RUN_DIR:?Set a fresh RUN_DIR}"
: "${SGE_TASK_ID:?Run as a four-task array}"
: "${MAX_READS:=0}"
libraries=(C1 C2 T1 T2)
library="${libraries[$((SGE_TASK_ID - 1))]}"
trap 'status=$?; if (( status != 0 )); then printf "exit=%s\n" "$status" > "${RUN_DIR}/_FAILED.${SGE_TASK_ID}"; fi' EXIT
eval "$("${HOME}/my-conda/condabin/conda" shell.bash hook)"
conda activate splitpipe
cd "${PROJECT_ROOT}"
echo "job=${JOB_ID}.${SGE_TASK_ID} host=$(hostname) library=${library}"
grep Cpus_allowed_list /proc/self/status
python -B scripts/qc_grna_spacer_lengths.py --config "${PROJECT_ROOT}/config.yaml" \
    --library "${library}" --output "${RUN_DIR}" --max-reads "${MAX_READS}"
