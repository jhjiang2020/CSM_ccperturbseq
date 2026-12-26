#!/bin/bash
#$ -N invalid_union
#$ -q broad
#$ -hard
#$ -l os=RedHat8,h_vmem=16G,h_rt=3:00:00
#$ -binding linear:1
#$ -t 1-4
#$ -tc 4
#$ -j y
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
: "${PROJECT_ROOT:?Set PROJECT_ROOT}"
: "${RUN_DIR:?Set RUN_DIR}"
: "${SGE_TASK_ID:?Run as an array}"
libraries=(C1 C2 T1 T2)
trap 'status=$?; if ((status != 0)); then echo "exit=$status" > "${RUN_DIR}/_FAILED.${SGE_TASK_ID}"; fi' EXIT
eval "$("${HOME}/my-conda/condabin/conda" shell.bash hook)"
conda activate splitpipe
export MPLCONFIGDIR="${TMPDIR:-/tmp}/invalid-union-${JOB_ID}-${SGE_TASK_ID}"
cd "${PROJECT_ROOT}"
args=()
if [[ -n "${GEX_ROOT:-}" ]];then args+=(--gex-root "${GEX_ROOT}");fi
python -B scripts/qc_grna_invalid_union.py --config config.yaml --output "${RUN_DIR}" --library "${libraries[$((SGE_TASK_ID-1))]}" "${args[@]}"
