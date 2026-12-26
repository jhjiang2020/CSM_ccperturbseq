#!/bin/bash
# ==============================================================================
# Step 5: Build Combined AnnData (run AFTER steps 1b and 4 complete)
# ==============================================================================
# Submit via submit_pipeline.sh (recommended), or manually:
#   qsub -hold_jid csm_step1b_combine,csm_step4_assign submit/submit_step5_anndata.sh
# ==============================================================================
# UGE Directives:
#$ -q broad
#$ -N csm_step5_anndata
#$ -j y
#$ -l h_vmem=32G
#$ -l h_rt=4:00:00
#$ -pe smp 1
#$ -binding linear:1

set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1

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
echo "  Step 5: Build Combined AnnData"
echo "  Host: $(hostname)"
echo "  Date: $(date)"
echo "  Job:  ${JOB_ID:-local}"
echo "=========================================="

# --- Optional pass-through flags (only when the caller gives them) ---
# Accepted as arguments after the script name or as qsub -v variables:
#   --legacy-step4           or CSM_LEGACY_STEP4=true
STEP_FLAGS=()
add_step_flag() {
    local flag="$1" present
    for present in ${STEP_FLAGS[@]+"${STEP_FLAGS[@]}"}; do
        [[ "${present}" == "${flag}" ]] && return 0
    done
    STEP_FLAGS+=("${flag}")
}
for argument in "$@"; do
    case "${argument}" in
        --legacy-step4) add_step_flag "${argument}" ;;
        *) echo "ERROR: unsupported argument ${argument} (accepted: --legacy-step4)" >&2; exit 2 ;;
    esac
done
case "${CSM_LEGACY_STEP4:-false}" in
    true) add_step_flag --legacy-step4 ;;
    false) ;;
    *) echo "ERROR: CSM_LEGACY_STEP4 must be true or false, got ${CSM_LEGACY_STEP4}" >&2; exit 2 ;;
esac
if [[ ${#STEP_FLAGS[@]} -gt 0 ]]; then echo "Pass-through flags: ${STEP_FLAGS[*]}"; fi

# --- Run ---
python "${SCRIPTS_DIR}/05_build_anndata.py" --config "${CONFIG}" \
    ${STEP_FLAGS[@]+"${STEP_FLAGS[@]}"}

echo ""
echo "Step 5 complete: $(date)"
