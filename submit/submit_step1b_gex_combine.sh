#!/bin/bash
# ==============================================================================
# Step 1b: Combine GEX sublibraries natively (run AFTER step1a array completes)
# ==============================================================================
# Submit via submit_pipeline.sh (recommended), or manually:
#   qsub -hold_jid csm_step1a_gex submit/submit_step1b_gex_combine.sh
# ==============================================================================
# UGE Directives:
#$ -q broad
#$ -N csm_step1b_combine
#$ -j y
#$ -l h_vmem=16G
#$ -l h_rt=4:00:00
#$ -pe smp 4
#$ -binding linear:4

set -euo pipefail
# Explicit tools use NSLOTS; nested numerical pools use one thread.
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1

# --- Configuration ---
if [[ -n "${CSM_CONFIG:-}" ]]; then
    CONFIG="${CSM_CONFIG}"
else
    SUBMIT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
    CONFIG="$(dirname "${SUBMIT_DIR}")/config.yaml"
fi

# --- Resolve project dir: env var > config (grep) > dirname(config) ---
if [[ -n "${CSM_PROJECT_DIR:-}" ]]; then
    PROJECT_DIR="${CSM_PROJECT_DIR}"
else
    PROJECT_DIR=$(grep '^ *project_dir:' "${CONFIG}" | head -1 | sed 's/.*: *"\{0,1\}\([^"]*\)"\{0,1\}/\1/')
fi
SCRIPTS_DIR="${PROJECT_DIR}/scripts"

# --- Initialize conda (parsed from config via grep — no python3 needed yet) ---
_CONDA_PREFIX=$(grep '^ *conda_prefix:' "${CONFIG}" | head -1 | sed 's/.*: *"\{0,1\}\([^"]*\)"\{0,1\}/\1/')
_CONDA_ENV=$(grep '^ *conda_env:' "${CONFIG}" | head -1 | sed 's/.*: *"\{0,1\}\([^"]*\)"\{0,1\}/\1/')
[[ -n "${_CONDA_PREFIX}" && -n "${_CONDA_ENV}" ]] || { echo "ERROR: Configure environment.conda_prefix and environment.conda_env" >&2; exit 1; }
CONDA_PREFIX="${_CONDA_PREFIX}"
CONDA_ENV="${_CONDA_ENV}"
[[ -x "${CONDA_PREFIX}/condabin/conda" ]] || { echo "ERROR: Missing configured Conda: ${CONDA_PREFIX}/condabin/conda" >&2; exit 1; }
eval "$(${CONDA_PREFIX}/condabin/conda shell.bash hook)"
conda activate "${CONDA_ENV}"

LOG_DIR=$(python3 -c "import yaml; print(yaml.safe_load(open('${CONFIG}'))['paths'].get('log_dir', '${PROJECT_DIR}/logs'))")
mkdir -p "${LOG_DIR}"

echo "=========================================="
echo "  Step 1b: Combine GEX Sublibraries"
echo "  Host: $(hostname)"
echo "  Date: $(date)"
echo "  Job:  ${JOB_ID:-local}"
echo "  Cores: ${NSLOTS:-4} (combine is one process; the slots hold its memory)"
echo "=========================================="

# Every route (STAR unique, STAR fractional, kallisto) is combined natively by
# combine_kallisto_gex.py, which validates each library's sealed Step 1a
# completion (gex_alignment.validate_completion) and refuses legacy (Parse-made)
# or mixed output directories. No Parse code is used.
OUTPUT_DIR=$(python3 -c "import yaml; cfg=yaml.safe_load(open('${CONFIG}')); print(cfg['paths']['output_dir'])")
COMB_OUT="${OUTPUT_DIR}/gex_combined"
echo "Output:       ${COMB_OUT}"
echo ""

# Fail before combine when an enabled Step 1a filter run is incomplete or was
# generated from a different guide reference.
python3 "${SCRIPTS_DIR}/validate_gex_filter_manifests.py" --config "${CONFIG}"

python3 "${SCRIPTS_DIR}/combine_kallisto_gex.py" --config "${CONFIG}"

echo ""
echo "Step 1b complete: $(date)"
echo "Combined output: ${COMB_OUT}"
