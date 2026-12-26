#!/bin/bash
# ==============================================================================
# Step 1c aggregate: validate every library and build the GEX-only identity arm
# ==============================================================================
#$ -q broad
#$ -N csm_step1c_aggregate
#$ -j y
#$ -l h_vmem=32G
#$ -l h_rt=8:00:00
#$ -pe smp 4
#$ -binding linear:4

set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1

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

_CONDA_PREFIX=$(grep '^ *conda_prefix:' "${CONFIG}" | head -1 | sed 's/.*: *"\{0,1\}\([^"]*\)"\{0,1\}/\1/')
_CONDA_ENV=$(grep '^ *conda_env:' "${CONFIG}" | head -1 | sed 's/.*: *"\{0,1\}\([^"]*\)"\{0,1\}/\1/')
[[ -n "${_CONDA_PREFIX}" && -n "${_CONDA_ENV}" ]] || { echo "ERROR: Configure environment.conda_prefix and environment.conda_env" >&2; exit 1; }
CONDA_PREFIX="${_CONDA_PREFIX}"
CONDA_ENV="${_CONDA_ENV}"
[[ -x "${CONDA_PREFIX}/condabin/conda" ]] || { echo "ERROR: Missing configured Conda: ${CONDA_PREFIX}/condabin/conda" >&2; exit 1; }
eval "$("${CONDA_PREFIX}/condabin/conda" shell.bash hook)"
conda activate "${CONDA_ENV}"

echo "=========================================="
echo "  Step 1c aggregate: GEX guide identity"
echo "  Host: $(hostname)"
echo "  Date: $(date)"
echo "  Job:  ${JOB_ID:-local}"
echo "=========================================="

# --- Optional pass-through flags (only when the caller gives them) ---
# Accepted as arguments after the script name or as qsub -v variables:
#   --legacy-step3           or CSM_LEGACY_STEP3=true
#   --allow-missing-library  or CSM_ALLOW_MISSING_LIBRARY=true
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
        --legacy-step3) add_step_flag "${argument}" ;;
        --allow-missing-library) add_step_flag "${argument}" ;;
        *) echo "ERROR: unsupported argument ${argument} (accepted: --legacy-step3 --allow-missing-library)" >&2; exit 2 ;;
    esac
done
case "${CSM_LEGACY_STEP3:-false}" in
    true) add_step_flag --legacy-step3 ;;
    false) ;;
    *) echo "ERROR: CSM_LEGACY_STEP3 must be true or false, got ${CSM_LEGACY_STEP3}" >&2; exit 2 ;;
esac
case "${CSM_ALLOW_MISSING_LIBRARY:-false}" in
    true) add_step_flag --allow-missing-library ;;
    false) ;;
    *) echo "ERROR: CSM_ALLOW_MISSING_LIBRARY must be true or false, got ${CSM_ALLOW_MISSING_LIBRARY}" >&2; exit 2 ;;
esac
if [[ ${#STEP_FLAGS[@]} -gt 0 ]]; then echo "Pass-through flags: ${STEP_FLAGS[*]}"; fi

python3 "${PROJECT_DIR}/scripts/validate_step1c_manifests.py" --config "${CONFIG}"
python3 "${PROJECT_DIR}/scripts/04_assign_grna_to_cells.py" \
    --config "${CONFIG}" \
    --source-mode gex \
    --ncpus "${NSLOTS:-4}" \
    ${STEP_FLAGS[@]+"${STEP_FLAGS[@]}"}

echo "Step 1c aggregate complete: $(date)"
