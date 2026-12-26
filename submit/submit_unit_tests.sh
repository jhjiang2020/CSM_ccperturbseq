#!/bin/bash
# ==============================================================================
# Unit-test runner (compute job): python -m unittest -v in a pipeline environment
# ==============================================================================
# Runs stdlib unittest modules from the repository root on a compute node and
# leaves a log plus one sentinel in a job directory on the shared filesystem.
# Never run the tests on a login host.
#
# Usage (from the repository root on a login host, after `reuse -q UGER`):
#
#   ROOT=/medpop/rgupta/Jiahao/TIMI/CSM_ccperturbseq
#   RUN=${ROOT}/output/native_gex_v3_validation_20261224/jobs/unit_$(date -u +%Y%m%dT%H%M%S)
#   mkdir -p "${RUN}"
#   qsub -terse -v "PROJECT_ROOT=${ROOT},RUN_DIR=${RUN}" -o "${RUN}/job.\$JOB_ID.log" \
#        submit/submit_unit_tests.sh tests.test_barcode_layout tests.test_barcode_sets
#
#   # no module names: discovery under tests/
#   qsub -terse -v "PROJECT_ROOT=${ROOT},RUN_DIR=${RUN}" -o "${RUN}/job.\$JOB_ID.log" \
#        submit/submit_unit_tests.sh
#
#   # the sealed shared environment instead of the default
#   qsub -terse -v "PROJECT_ROOT=${ROOT},RUN_DIR=${RUN},CSM_TEST_ENV=splitpipe-share" ...
#
# Arguments: unittest targets (for example tests.test_barcode_layout, or
#            tests.test_x.SomeTest.test_y). None = `unittest discover -s tests`.
#
# Variables (qsub -v):
#   PROJECT_ROOT      Tree whose tests/ and scripts/ are used. Falls back to
#                     CSM_PROJECT_DIR, then the submission directory.
#   RUN_DIR           Job directory. Default:
#                     <PROJECT_ROOT>/output/native_gex_v3_validation_20261224/jobs/unit_<UTC timestamp>
#   CSM_TEST_ENV      splitpipe (default), splitpipe-share, another environment
#                     name under CSM_CONDA_ENV_ROOT, or an absolute prefix.
#   CSM_CONDA_ENV_ROOT  Default /medpop/rgupta/Jiahao/conda/envs
#   CONDA_EXE         Conda executable. Default: <environment prefix>/condabin/conda
#   CSM_TEST_PATTERN  Discovery pattern when no targets are given (default test*.py).
#
# Outputs in RUN_DIR:
#   tests.log   header (job, host, environment, versions) + full unittest output
#   DONE        written only when unittest exits 0 (UTC time, job id)
#   FAILED      written on any other outcome (UTC time, job id, exit status)
#
# Monitor from the workstation by waiting for RUN_DIR/DONE or RUN_DIR/FAILED on
# the mounted filesystem; do not poll inside an SSH session.
# ==============================================================================
# UGE Directives:
#$ -q broad
#$ -N csm_unit_tests
#$ -j y
#$ -l os=RedHat8
#$ -l h_vmem=8G
#$ -l h_rt=1:00:00
#$ -pe smp 1
#$ -binding linear:1

set -euo pipefail
# Tests are single-process unless a test forks; nested numerical pools use one thread.
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export NUMBA_NUM_THREADS="${NSLOTS:-1}"
export PYTHONDONTWRITEBYTECODE=1

# --- Repository root ---
PROJECT_ROOT="${PROJECT_ROOT:-${CSM_PROJECT_DIR:-}}"
if [[ -z "${PROJECT_ROOT}" ]]; then
    for candidate in "${SGE_O_WORKDIR:-}" "$(cd "$(dirname "${BASH_SOURCE[0]}")/.." 2>/dev/null && pwd -P)"; do
        if [[ -n "${candidate}" && -d "${candidate}/tests" && -d "${candidate}/scripts" ]]; then
            PROJECT_ROOT="${candidate}"
            break
        fi
    done
fi
if [[ -z "${PROJECT_ROOT}" || ! -d "${PROJECT_ROOT}/tests" ]]; then
    echo "ERROR: Set PROJECT_ROOT to a tree containing tests/ and scripts/" >&2
    exit 2
fi

# --- Job directory and sentinels ---
JOB_LABEL="${JOB_ID:-local}"
: "${RUN_DIR:=${PROJECT_ROOT}/output/native_gex_v3_validation_20261224/jobs/unit_$(date -u +%Y%m%dT%H%M%S)}"
mkdir -p "${RUN_DIR}"
LOG="${RUN_DIR}/tests.log"
rm -f "${RUN_DIR}/DONE" "${RUN_DIR}/FAILED"
finish() {
    local status=$?
    if (( status == 0 )); then
        printf '%s job=%s exit=0\n' "$(date -u +%FT%TZ)" "${JOB_LABEL}" > "${RUN_DIR}/DONE"
    else
        printf '%s job=%s exit=%s\n' "$(date -u +%FT%TZ)" "${JOB_LABEL}" "${status}" > "${RUN_DIR}/FAILED"
    fi
}
trap finish EXIT

# --- Environment (selected by name or absolute prefix; activated by prefix) ---
: "${CSM_TEST_ENV:=splitpipe}"
: "${CSM_CONDA_ENV_ROOT:=/medpop/rgupta/Jiahao/conda/envs}"
if [[ "${CSM_TEST_ENV}" == /* ]]; then
    ENV_PREFIX="${CSM_TEST_ENV%/}"
else
    ENV_PREFIX="${CSM_CONDA_ENV_ROOT%/}/${CSM_TEST_ENV}"
fi
if [[ ! -d "${ENV_PREFIX}/conda-meta" ]]; then
    echo "ERROR: Not a conda environment prefix: ${ENV_PREFIX} (CSM_TEST_ENV=${CSM_TEST_ENV})" >&2
    exit 2
fi
CONDA_EXE="${CONDA_EXE:-${ENV_PREFIX}/condabin/conda}"
if [[ ! -x "${CONDA_EXE}" ]]; then
    echo "ERROR: Conda executable is missing: ${CONDA_EXE} (set CONDA_EXE)" >&2
    exit 2
fi
eval "$("${CONDA_EXE}" shell.bash hook)"
conda activate "${ENV_PREFIX}"
PYTHON_BIN="$(command -v python)"
case "${PYTHON_BIN}" in
    "${ENV_PREFIX}"/*) ;;
    *) echo "ERROR: python resolves outside the selected environment: ${PYTHON_BIN}" >&2; exit 2 ;;
esac

export PYTHONPATH="${PROJECT_ROOT}${PYTHONPATH:+:${PYTHONPATH}}"
export MPLCONFIGDIR="${TMPDIR:-/tmp}/csm-unit-mpl-${JOB_LABEL}"
export XDG_CACHE_HOME="${TMPDIR:-/tmp}/csm-unit-cache-${JOB_LABEL}"
export NUMBA_CACHE_DIR="${TMPDIR:-/tmp}/csm-unit-numba-${JOB_LABEL}"

cd "${PROJECT_ROOT}"

{
    echo "=========================================="
    echo "  Unit tests (python -m unittest -v)"
    echo "  Date:         $(date -u +%FT%TZ)"
    echo "  Job:          ${JOB_LABEL}"
    echo "  Host:         $(hostname)"
    echo "  Project root: ${PROJECT_ROOT}"
    echo "  Run dir:      ${RUN_DIR}"
    echo "  Environment:  ${CSM_TEST_ENV} -> ${CONDA_PREFIX:-unset}"
    echo "  Python:       ${PYTHON_BIN} ($(python -c 'import platform; print(platform.python_version())'))"
    echo "  Slots:        ${NSLOTS:-1}; $(grep Cpus_allowed_list /proc/self/status 2>/dev/null | tr -s '\t ' ' ' || true)"
    echo "  Threads:      OMP=${OMP_NUM_THREADS} OPENBLAS=${OPENBLAS_NUM_THREADS} MKL=${MKL_NUM_THREADS} NUMEXPR=${NUMEXPR_NUM_THREADS} NUMBA=${NUMBA_NUM_THREADS}"
    if (( $# > 0 )); then
        echo "  Targets:      $*"
    else
        echo "  Targets:      discovery under tests/ (pattern ${CSM_TEST_PATTERN:-test*.py})"
    fi
    echo "=========================================="
} > "${LOG}"

status=0
if (( $# > 0 )); then
    python -B -m unittest -v "$@" >> "${LOG}" 2>&1 || status=$?
else
    python -B -m unittest discover -s tests -p "${CSM_TEST_PATTERN:-test*.py}" -v >> "${LOG}" 2>&1 || status=$?
fi
printf '\n[submit_unit_tests] %s unittest exit=%s\n' "$(date -u +%FT%TZ)" "${status}" >> "${LOG}"

echo "job=${JOB_LABEL} host=$(hostname) env=${CONDA_PREFIX:-unset} log=${LOG} unittest_exit=${status}"
tail -n 15 "${LOG}"
exit "${status}"
