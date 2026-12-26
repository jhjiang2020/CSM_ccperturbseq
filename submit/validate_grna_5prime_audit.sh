#!/bin/bash
#$ -N spacer_validate
#$ -q broad
#$ -hard
#$ -l os=RedHat8,h_vmem=8G,h_rt=0:30:00
#$ -binding linear:1
#$ -j y
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
: "${PROJECT_ROOT:?}"
eval "$("${HOME}/my-conda/condabin/conda" shell.bash hook)"
conda activate splitpipe
cd "${PROJECT_ROOT}"
python -B scripts/qc_grna_5prime_benchmark.py
