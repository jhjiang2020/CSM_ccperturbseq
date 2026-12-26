#!/bin/bash
# ==============================================================================
# Build a GEX reference directory (gene tables + STAR index) on a compute node.
# ==============================================================================
# Every argument after the script name goes to scripts/build_gex_reference.py:
#
#   qsub -o /medpop/rgupta/Jiahao/TIMI/CSM_ccperturbseq/logs \
#        -v CSM_CONFIG=/medpop/rgupta/Jiahao/TIMI/CSM_ccperturbseq/config.yaml \
#        submit/submit_build_gex_reference.sh \
#        --genome-name hg38 --fasta <genome.fa> --gtf <genes.gtf.gz> \
#        --output-dir <new reference directory>
#
# Add --tables-only and/or --compare-to <existing reference directory> as needed.
# The config is read only for environment.conda_prefix, environment.conda_env
# and paths.project_dir.
#
# Completion without polling the scheduler: the builder moves the finished
# directory into place in one step, so <output-dir>/gex_reference_manifest.json
# exists only after a complete build. A failed build leaves no <output-dir>; a
# failed STAR run leaves its log in <output-dir>.failed.log.
# Exit codes: 0 built; 1 built, but --compare-to found differences; 2 error.
# ==============================================================================
# UGE Directives (16 slots x 8 GiB; h_vmem is per slot):
#$ -q broad
#$ -N csm_build_gex_ref
#$ -j y
#$ -pe smp 16
#$ -binding linear:16
#$ -l h_vmem=8G
#$ -l h_rt=12:00:00
#$ -l os=RedHat8

set -euo pipefail
# STAR and pigz take their thread count from --threads; numerical pools inside
# Python stay single-threaded.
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
if [[ ! -f "${PROJECT_DIR}/scripts/build_gex_reference.py" ]]; then
    echo "ERROR: scripts/build_gex_reference.py not found under paths.project_dir (${PROJECT_DIR}) of ${CONFIG}" >&2
    exit 2
fi

# --- Initialize conda ---
eval "$("${_CONDA_PREFIX}/condabin/conda" shell.bash hook)"
conda activate "${_CONDA_ENV}"
export PYTHONDONTWRITEBYTECODE=1

echo "[build_gex_reference] host=$(hostname -s) env=${_CONDA_ENV} nslots=${NSLOTS:-16} config=${CONFIG}"
python3 "${PROJECT_DIR}/scripts/build_gex_reference.py" --threads "${NSLOTS:-16}" "$@"
