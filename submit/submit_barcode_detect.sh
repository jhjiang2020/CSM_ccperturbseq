#!/bin/bash
# ==============================================================================
# Barcode-layout auto-detection (DESIGN.md section 8) on a compute node.
# ==============================================================================
# Every argument after the script name goes to scripts/barcode_detect.py.
# Submit through the resource profile 'barcode_detect' of
# scripts/uger_resources.py (4 slots x 4 GiB, 2 h, os=RedHat8; uger.barcode_detect
# in the config overrides it), which also records the submission:
#
#   python3 scripts/uger_resources.py \
#       --config /medpop/rgupta/Jiahao/TIMI/CSM_ccperturbseq/config.yaml \
#       --submit-profile barcode_detect -- \
#       -N csm_barcode_detect -j y -o /medpop/rgupta/Jiahao/logs/CSM_ccperturbseq/ \
#       -v CSM_CONFIG=/medpop/rgupta/Jiahao/TIMI/CSM_ccperturbseq/config.yaml \
#       submit/submit_barcode_detect.sh --library C1 --arm gex
#
#   # a barcode_layout block inferred from the reads (printed to the job log)
#   ... submit/submit_barcode_detect.sh --library C1 --arm gex --suggest
#
# (From a launcher that sources submit/uger_common.sh: csm_qsub barcode_detect ...)
# A plain qsub of this file uses the #$ defaults below, which equal the profile.
#
# --arm grna is held on the library's GEX Step 1a, as Step 2 is: its cross-arm
# checks (A8, A8b) read the Step 1a process directory. Submit it after Step 1a
# with -hold_jid <Step 1a job id>. A Step 1a process directory that exists but
# has not finished (no run_definition.json, or no barcode_calibration.tsv.gz
# beside it) stops the job with one ERROR line and exit 2 instead of a layout
# error; barcode_extraction.require_step1a_contract: false lifts the hold.
#
# The report is written to <paths.output_dir>/layout_detection/
# <library>_<arm>_layout_detection.{json,txt} unless --out-dir is given; the
# JSON appears only when complete (atomic rename), so wait for it on the
# shared mount instead of polling the scheduler.
# Exit codes: 0 no blocking finding; 1 a blocking finding; 2 invalid config,
# inputs or arguments.
# ==============================================================================
# UGE Directives (4 slots x 4 GiB; h_vmem is per slot):
#$ -q broad
#$ -N csm_barcode_detect
#$ -j y
#$ -l os=RedHat8
#$ -pe smp 4
#$ -binding linear:4
#$ -l h_vmem=4G
#$ -l h_rt=2:00:00

set -euo pipefail
# The detector is single-process; pigz decompresses with the remaining slots.
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1

# --- Configuration ---
# CSM_CONFIG is passed via qsub -v. The BASH_SOURCE fallback serves interactive
# (qrsh) runs from a checkout; a batch job runs from a spooled copy of this file.
if [[ -n "${CSM_CONFIG:-}" ]]; then
    CONFIG="${CSM_CONFIG}"
elif [[ -n "${CSM_PROJECT_DIR:-}" ]]; then
    CONFIG="${CSM_PROJECT_DIR}/config.yaml"
else
    SUBMIT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
    CONFIG="$(dirname "${SUBMIT_DIR}")/config.yaml"
fi
if [[ ! -f "${CONFIG}" ]]; then
    echo "ERROR: config file not found: ${CONFIG}. Pass it with qsub -v CSM_CONFIG=<path to config.yaml>." >&2
    exit 2
fi

config_value() {
    sed -n "s/^ *$1: *\"\{0,1\}\([^\"#]*\)\"\{0,1\}.*/\1/p" "${CONFIG}" | head -1 | sed 's/ *$//'
}

PROJECT_DIR="${CSM_PROJECT_DIR:-$(config_value project_dir)}"
_CONDA_PREFIX="$(config_value conda_prefix)"
_CONDA_ENV="$(config_value conda_env)"
if [[ -z "${_CONDA_PREFIX}" || -z "${_CONDA_ENV}" ]]; then
    echo "ERROR: environment.conda_prefix and environment.conda_env are required in ${CONFIG}" >&2
    exit 2
fi
if [[ ! -x "${_CONDA_PREFIX}/condabin/conda" ]]; then
    echo "ERROR: configured conda executable is missing: ${_CONDA_PREFIX}/condabin/conda" >&2
    exit 2
fi
if [[ ! -f "${PROJECT_DIR}/scripts/barcode_detect.py" ]]; then
    echo "ERROR: scripts/barcode_detect.py not found under paths.project_dir (${PROJECT_DIR}) of ${CONFIG}" >&2
    exit 2
fi

# --- Initialize conda ---
eval "$("${_CONDA_PREFIX}/condabin/conda" shell.bash hook)"
conda activate "${_CONDA_ENV}"
export PYTHONDONTWRITEBYTECODE=1

echo "[barcode_detect] host=$(hostname -s) env=${_CONDA_ENV} nslots=${NSLOTS:-4} config=${CONFIG}"
python3 "${PROJECT_DIR}/scripts/barcode_detect.py" --config "${CONFIG}" "$@"
