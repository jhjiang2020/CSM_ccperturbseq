#!/bin/bash
# ==============================================================================
# Step 2: Extract gRNA Barcodes (ARRAY JOB — one task per sublibrary)
# ==============================================================================
# Submit via submit_pipeline.sh (recommended), or manually:
#   qsub -t 1-N submit/submit_step2_barcodes.sh
# ==============================================================================
# UGE Directives:
#$ -q broad
#$ -N csm_step2_bc
#$ -j y
#$ -l h_vmem=4G
#$ -l h_rt=12:00:00
#$ -pe smp 1
#$ -binding linear:1
# NOTE: -t (array range) and -o (log dir) are set dynamically by submit_pipeline.sh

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

# --- Map task ID to sublibrary ---
LIB_NAME=$(python3 -c "
import yaml
with open('${CONFIG}') as f:
    cfg = yaml.safe_load(f)
libs = cfg['libraries']
idx = ${SGE_TASK_ID} - 1
if idx >= len(libs):
    raise IndexError(f'Task ID ${SGE_TASK_ID} exceeds number of libraries ({len(libs)})')
print(libs[idx]['sublibrary_name'])
")

echo "=========================================="
echo "  Step 2: Extract gRNA Barcodes (task ${SGE_TASK_ID})"
echo "  Host:       $(hostname)"
echo "  Date:       $(date)"
echo "  Job:        ${JOB_ID}.${SGE_TASK_ID}"
echo "  Sublibrary: ${LIB_NAME}"
echo "=========================================="

# --- GEX Step 1a calibration (DESIGN.md section 8, check A8b) ---
# With barcode_extraction.require_step1a_contract (default true) and a native
# Step 1a directory, Step 2 compares its calibration triples with the GEX
# calibration table process/barcode_calibration.tsv.gz. A native directory
# without that table is an incomplete Step 1a: stop here instead of letting the
# cross-arm check be skipped. A Parse-made (legacy) Step 1a has no such table.
(cd "${PROJECT_DIR}" && python3 - "${CONFIG}" "${LIB_NAME}" <<'PY'
import sys
from pathlib import Path

import yaml

from scripts.barcode_contract import resolve_step1a_process_dir

config_path, library = Path(sys.argv[1]), sys.argv[2]
cfg = yaml.safe_load(config_path.read_text()) or {}
extraction = cfg.get("barcode_extraction") or {}
if extraction.get("require_step1a_contract", True) is False:
    print("Step 1a contract check: off (barcode_extraction.require_step1a_contract: false)")
    sys.exit(0)
process = resolve_step1a_process_dir({**cfg, "barcode_extraction": extraction}, config_path, library)
if not (process / "run_definition.json").is_file():
    print(f"Step 1a calibration: {process} is not a native Step 1a directory; Step 2 checks its contract")
    sys.exit(0)
calibration = process / "barcode_calibration.tsv.gz"
if not calibration.is_file():
    sys.exit(f"ERROR: {calibration} is missing although {process / 'run_definition.json'} exists: "
             f"GEX Step 1a of {library} did not finish (barcode_extraction.step1a_process_template); "
             "rerun Step 1a before Step 2")
print(f"Step 1a calibration: {calibration}")
PY
)

# --- Run ---
python "${SCRIPTS_DIR}/02_extract_grna_barcodes.py" \
    --config "${CONFIG}" \
    --library "${LIB_NAME}"

echo ""
echo "Step 2 complete for ${LIB_NAME}: $(date)"
