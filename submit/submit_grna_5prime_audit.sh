#!/bin/bash
#$ -N spacer_5prime
#$ -q broad
#$ -hard
#$ -l os=RedHat8,h_vmem=24G,h_rt=3:00:00
#$ -binding linear:1
#$ -t 1-4
#$ -tc 4
#$ -j y
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
: "${PROJECT_ROOT:?}" "${RUN_DIR:?}" "${SGE_TASK_ID:?}"
libraries=(C1 C2 T1 T2)
trap 'status=$?; if ((status != 0)); then echo "exit=$status" > "${RUN_DIR}/_FAILED.${SGE_TASK_ID}"; fi' EXIT
eval "$("${HOME}/my-conda/condabin/conda" shell.bash hook)"
conda activate splitpipe
[[ "${CONDA_PREFIX}" == /medpop/rgupta/Jiahao/conda/envs/splitpipe ]]
cd "${PROJECT_ROOT}"
if [[ "${POLICY_MODE:-linked}" == independent ]]; then
    python -B scripts/qc_grna_spacer_independent.py --output "${RUN_DIR}" --library "${libraries[$((SGE_TASK_ID-1))]}"
else
    python -B scripts/qc_grna_5prime_audit.py --config config.yaml --output "${RUN_DIR}" --library "${libraries[$((SGE_TASK_ID-1))]}" --max-reads "${MAX_READS:-0}"
fi
