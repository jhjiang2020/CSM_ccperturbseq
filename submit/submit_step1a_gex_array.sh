#!/bin/bash
# ==============================================================================
# Step 1a: native GEX processing per sublibrary (ARRAY JOB, one task per library)
# ==============================================================================
# Submit via submit_pipeline.sh (recommended), or manually:
#   qsub -t 1-N submit/submit_step1a_gex_array.sh
#
# Each task runs scripts/run_gex_step1a.py for libraries[SGE_TASK_ID]:
# preprocess (barcode decoding, layout checks, decontamination hook, TSO trim),
# then STAR + the native counter or kallisto, cell calling and the sealed
# process/{backend}.complete.json. No Parse code is used.
# ==============================================================================
# UGE Directives:
#$ -q broad
#$ -N csm_step1a_gex
#$ -j y
#$ -l h_vmem=8G
#$ -l h_rt=48:00:00
#$ -pe smp 16
#$ -binding linear:16
# NOTE: -t (array range) and -o (log dir) are set dynamically by submit_pipeline.sh

set -euo pipefail
# Explicit tools use NSLOTS; nested numerical pools use one thread.
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1

# --- Configuration ---
# CSM_CONFIG is passed via qsub -v from submit_pipeline.sh.
# Falls back to BASH_SOURCE derivation for local/interactive runs.
if [[ -n "${CSM_CONFIG:-}" ]]; then
    CONFIG="${CSM_CONFIG}"
else
    SUBMIT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
    CONFIG="$(dirname "${SUBMIT_DIR}")/config.yaml"
fi

if [[ -n "${CSM_PROJECT_DIR:-}" ]]; then
    PROJECT_DIR="${CSM_PROJECT_DIR}"
else
    PROJECT_DIR=$(grep '^ *project_dir:' "${CONFIG}" | head -1 | sed 's/.*: *"\{0,1\}\([^"]*\)"\{0,1\}/\1/')
fi
SCRIPTS_DIR="${PROJECT_DIR}/scripts"

# --- Initialize conda (parsed from config via grep — no python3 needed yet) ---
_CONDA_PREFIX=$(grep '^ *conda_prefix:' "${CONFIG}" | head -1 | sed 's/.*: *"\{0,1\}\([^"]*\)"\{0,1\}/\1/')
_CONDA_ENV=$(grep '^ *conda_env:' "${CONFIG}" | head -1 | sed 's/.*: *"\{0,1\}\([^"]*\)"\{0,1\}/\1/')
if [[ -z "${_CONDA_PREFIX}" || -z "${_CONDA_ENV}" ]]; then
    echo "ERROR: environment.conda_prefix and environment.conda_env are required in ${CONFIG}" >&2
    exit 1
fi
CONDA_PREFIX="${_CONDA_PREFIX}"
CONDA_ENV="${_CONDA_ENV}"
if [[ ! -x "${CONDA_PREFIX}/condabin/conda" ]]; then
    echo "ERROR: configured conda executable is missing: ${CONDA_PREFIX}/condabin/conda" >&2
    exit 1
fi
eval "$(${CONDA_PREFIX}/condabin/conda shell.bash hook)"
conda activate "${CONDA_ENV}"

LOG_DIR=$(python3 -c "import yaml; print(yaml.safe_load(open('${CONFIG}'))['paths'].get('log_dir', '$(dirname \"${CONFIG}\")/logs'))")
mkdir -p "${LOG_DIR}"

TASK_ID="${SGE_TASK_ID:?SGE_TASK_ID is not set: submit as an array job (qsub -t 1-N) or export SGE_TASK_ID=<1-based libraries[] position>}"

echo "=========================================="
echo "  Step 1a: native GEX (task ${TASK_ID})"
echo "  Host:       $(hostname)"
echo "  Date:       $(date)"
echo "  Job:        ${JOB_ID:-local}.${TASK_ID}"
echo "  Config:     ${CONFIG}"
echo "  Cores:      ${NSLOTS:-16}"
echo "=========================================="

python3 "${SCRIPTS_DIR}/run_gex_step1a.py" \
    --config "${CONFIG}" \
    --task-index "${TASK_ID}" \
    --threads "${NSLOTS:-16}"

echo ""
echo "Step 1a complete for task ${TASK_ID}: $(date)"
