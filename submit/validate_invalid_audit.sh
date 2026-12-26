#!/bin/bash
#$ -N test_invalid
#$ -q broad
#$ -hard
#$ -l os=RedHat8,h_vmem=16G,h_rt=0:30:00
#$ -binding linear:1
#$ -j y
set -euo pipefail
: "${PROJECT_ROOT:?Set PROJECT_ROOT}"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
export SEED_SCANNER="${PROJECT_ROOT}/output/gex_invalid_guides_20261023/bin/gex_guide_seed_scan"
export MPLCONFIGDIR="${TMPDIR:-/tmp}/invalid-tests-${JOB_ID}"
eval "$("${HOME}/my-conda/condabin/conda" shell.bash hook)"
conda activate splitpipe
cd "${PROJECT_ROOT}"
python -B -m unittest discover -s tests -p 'test_qc_grna_invalid*.py' -v
python -B -m unittest discover -s tests -p test_gex_seed_scanner.py -v
conda activate csm_analysis
cd "${PROJECT_ROOT}/analysis"
python -B -m unittest discover -s tests -p test_invalid_construct_kd.py -v
