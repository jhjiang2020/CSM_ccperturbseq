#!/bin/bash
#$ -N validate_guide_refresh
#$ -q broad
#$ -hard
#$ -l os=RedHat8,h_vmem=8G,h_rt=1:00:00
#$ -binding linear:1
#$ -j y
set -euo pipefail
: "${PROJECT_ROOT:?}" "${REFRESH_OUT:?}"
eval "$("${HOME}/my-conda/condabin/conda" shell.bash hook)"
conda activate splitpipe
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
cd "$PROJECT_ROOT"
trap 'status=$?; if ((status)); then echo "$status" > "$REFRESH_OUT/jobs/_TESTS_FAILED.$JOB_ID"; fi' EXIT
python -B -m unittest discover -s tests -p 'test_step1c_*.py' -v
date -u +%FT%TZ > "$REFRESH_OUT/jobs/_TESTS_SUCCESS.$JOB_ID"
