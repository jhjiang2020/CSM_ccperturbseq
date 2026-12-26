#!/usr/bin/env bash
# Unified UGER entry point for pilot GEX/gRNA read recovery, rarefaction,
# saturation, and integrated raw-guide diagnostics.
#
# Submit from a Broad login node:
#   bash submit/submit_gex_grna_read_recovery.sh
#
# Optional environment overrides retain the former CSM_PILOT_AUDIT_* names.

set -euo pipefail

# Unified optional uger: settings; CSM_RESOURCE_CONFIG can select another YAML.
source "$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/uger_common.sh"

PROJECT_DIR="${CSM_PROJECT_DIR:-/medpop/rgupta/Jiahao/TIMI/CSM_ccperturbseq}"
CONFIG="${CSM_READ_RECOVERY_CONFIG:-${CSM_PILOT_AUDIT_CONFIG:-${PROJECT_DIR}/config.yaml}}"
REPORT_DIR="${CSM_READ_RECOVERY_REPORT_DIR:-${CSM_PILOT_AUDIT_REPORT_DIR:-${PROJECT_DIR}/docs/assets/pilot_4_sublib_audit}}"
WORK_DIR="${CSM_READ_RECOVERY_WORK_DIR:-${CSM_PILOT_AUDIT_WORK_DIR:-${PROJECT_DIR}/output/pilot_4_sublib_audit/work}}"
REPORT_PATH="${CSM_READ_RECOVERY_REPORT_PATH:-${CSM_PILOT_AUDIT_REPORT_PATH:-${PROJECT_DIR}/docs/PILOT_4_SUBLIB_TECHNICAL_AUDIT.md}}"
LOG_DIR="${CSM_READ_RECOVERY_LOG_DIR:-${PROJECT_DIR}/output/pilot_4_sublib_audit/logs/read_recovery}"
SKIP_FASTQ_COUNT="${CSM_READ_RECOVERY_SKIP_FASTQ_COUNT:-false}"
STAGE="${CSM_READ_RECOVERY_STAGE:-}"
SCRIPT_PATH="${PROJECT_DIR}/submit/submit_gex_grna_read_recovery.sh"

activate_splitpipe() {
    local conda_prefix
    conda_prefix=$(awk '
        /^environment:/ { in_environment=1; next }
        in_environment && /^[^[:space:]]/ { exit }
        in_environment && /^[[:space:]]+conda_prefix:/ {
            line=$0
            sub(/^[^:]*:[[:space:]]*/, "", line)
            gsub(/"/, "", line)
            print line
            exit
        }
    ' "${CONFIG}")
    [[ -n "${conda_prefix}" ]]
    # shellcheck disable=SC1090
    source "${conda_prefix}/etc/profile.d/conda.sh"
    local conda_env
    conda_env=$(sed -n 's/^ *conda_env: *"\{0,1\}\([^"#]*\)"\{0,1\}.*/\1/p' "${CONFIG}" | head -1)
    [[ -n "${conda_env}" ]] || { echo 'Configure environment.conda_env' >&2; return 1; }
    conda activate "${conda_env}"
}

library_count() {
    awk '
        /^[[:space:]]*libraries:[[:space:]]*$/ { in_libraries=1; next }
        in_libraries && /^[^[:space:]]/ { exit }
        in_libraries && /^[[:space:]]*-[[:space:]]+sublibrary_name:/ { count++ }
        END { print count + 0 }
    ' "${CONFIG}"
}

library_for_index() {
    local index="$1"
    python - "${CONFIG}" "${index}" <<'PY'
import sys
import yaml

config_path, index = sys.argv[1], int(sys.argv[2])
with open(config_path) as handle:
    config = yaml.safe_load(handle)
print(config["libraries"][index]["sublibrary_name"])
PY
}

run_stage() {
    local task_id threads n_libraries library_index arm_index library
    activate_splitpipe
    cd "${PROJECT_DIR}"

    case "${STAGE}" in
        prepare)
            python -c 'import edlib, matplotlib, numpy, pandas, scipy, yaml'
            python scripts/pilot_screen_audit.py prepare-diagnostic \
                --config "${CONFIG}" \
                --work-dir "${WORK_DIR}" \
                --report-dir "${REPORT_DIR}"
            ;;
        rarefaction)
            task_id="${SGE_TASK_ID:?Run as a UGER array task}"
            threads="${NSLOTS:?UGER did not provide NSLOTS}"
            n_libraries=$(library_count)
            library_index=$(( (task_id - 1) % n_libraries ))
            arm_index=$(( (task_id - 1) / n_libraries ))
            [[ "${arm_index}" -le 1 ]]
            library=$(library_for_index "${library_index}")
            if [[ "${arm_index}" -eq 0 ]]; then
                arm="GEX"
            else
                arm="gRNA"
            fi
            echo "Read-recovery task ${task_id}: ${library} ${arm}; slots=${threads}"
            grep Cpus_allowed_list /proc/self/status
            if [[ "${SKIP_FASTQ_COUNT}" != "true" ]]; then
                python scripts/pilot_screen_audit.py count-fastq \
                    --config "${CONFIG}" \
                    --report-dir "${REPORT_DIR}" \
                    --library "${library}" \
                    --arm "${arm}" \
                    --threads "${threads}"
            fi
            python scripts/pilot_screen_audit.py downsample \
                --config "${CONFIG}" \
                --work-dir "${WORK_DIR}" \
                --report-dir "${REPORT_DIR}" \
                --library "${library}" \
                --arm "${arm}"
            ;;
        raw-guide)
            task_id="${SGE_TASK_ID:?Run as a UGER array task}"
            library_index=$(( task_id - 1 ))
            library=$(library_for_index "${library_index}")
            echo "Raw-guide diagnostic task ${task_id}: ${library}"
            python scripts/pilot_cell_guide_diagnostic.py scan-raw \
                --config "${CONFIG}" \
                --work-dir "${WORK_DIR}" \
                --report-dir "${REPORT_DIR}" \
                --library "${library}"
            ;;
        finalize)
            python -c 'import h5py, matplotlib, numpy, pandas, yaml'
            python scripts/pilot_screen_audit.py summarize \
                --config "${CONFIG}" \
                --report-dir "${REPORT_DIR}" \
                --work-dir "${WORK_DIR}" \
                --report-path "${REPORT_PATH}" \
                --require-matrix-validation \
                --require-downsampling \
                --require-raw-diagnostic
            ;;
        *)
            echo "Unknown internal stage: ${STAGE}" >&2
            exit 2
            ;;
    esac
}

submit_workflow() {
    local n_libraries common_vars prepare_spec prepare_id
    local rarefaction_spec rarefaction_id raw_spec raw_id final_spec

    set +u
    # shellcheck disable=SC1091
    source /broad/software/scripts/useuse
    set -u
    reuse -q UGER || true
    command -v qsub >/dev/null

    [[ -f "${CONFIG}" ]]
    mkdir -p "${LOG_DIR}" "${WORK_DIR}"
    n_libraries=$(library_count)
    [[ "${n_libraries}" -gt 0 ]]
    common_vars="CSM_PROJECT_DIR=${PROJECT_DIR},CSM_RESOURCE_CONFIG=${CSM_RESOURCE_CONFIG:-},CSM_READ_RECOVERY_CONFIG=${CONFIG},CSM_READ_RECOVERY_REPORT_DIR=${REPORT_DIR},CSM_READ_RECOVERY_WORK_DIR=${WORK_DIR},CSM_READ_RECOVERY_REPORT_PATH=${REPORT_PATH},CSM_READ_RECOVERY_LOG_DIR=${LOG_DIR},CSM_READ_RECOVERY_SKIP_FASTQ_COUNT=${SKIP_FASTQ_COUNT}"

    prepare_spec=$(csm_qsub read_recovery_prepare -terse -cwd -j y -o "${LOG_DIR}" \
        -N csm_read_prepare \
        -v "${common_vars},CSM_READ_RECOVERY_STAGE=prepare" "${SCRIPT_PATH}")
    prepare_id="${prepare_spec%%.*}"

    rarefaction_spec=$(csm_qsub read_recovery_depth -terse -cwd -j y -o "${LOG_DIR}" \
        -N csm_read_depth \
        -t "1-$((2 * n_libraries))" -hold_jid "${prepare_id}" \
        -v "${common_vars},CSM_READ_RECOVERY_STAGE=rarefaction" "${SCRIPT_PATH}")
    rarefaction_id="${rarefaction_spec%%.*}"

    raw_spec=$(csm_qsub read_recovery_rawguide -terse -cwd -j y -o "${LOG_DIR}" \
        -N csm_read_rawguide \
        -t "1-${n_libraries}" -hold_jid "${prepare_id}" \
        -v "${common_vars},CSM_READ_RECOVERY_STAGE=raw-guide" "${SCRIPT_PATH}")
    raw_id="${raw_spec%%.*}"

    final_spec=$(csm_qsub read_recovery_finalize -terse -cwd -j y -o "${LOG_DIR}" \
        -N csm_read_final \
        -hold_jid "${rarefaction_id},${raw_id}" \
        -v "${common_vars},CSM_READ_RECOVERY_STAGE=finalize" "${SCRIPT_PATH}")

    python - "${WORK_DIR}/read_recovery_submission_manifest.json" \
        "${prepare_spec}" "${rarefaction_spec}" "${raw_spec}" "${final_spec}" \
        "${n_libraries}" "${SKIP_FASTQ_COUNT}" <<'PY'
import json
import sys
import time
from pathlib import Path

destination, prepare, rarefaction, raw, final, n_libraries, skip = sys.argv[1:]
payload = {
    "schema_version": 1,
    "submitted_unix": time.time(),
    "library_count": int(n_libraries),
    "fastq_count_skipped": skip.lower() == "true",
    "prepare_job": prepare,
    "rarefaction_array_job": rarefaction,
    "raw_guide_array_job": raw,
    "finalizer_job": final,
    "dependency_order": [
        "prepare_job",
        ["rarefaction_array_job", "raw_guide_array_job"],
        "finalizer_job",
    ],
}
Path(destination).write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
PY

    echo "prepare=${prepare_spec}"
    echo "rarefaction=${rarefaction_spec}"
    echo "raw_guide=${raw_spec}"
    echo "finalize=${final_spec}"
    echo "manifest=${WORK_DIR}/read_recovery_submission_manifest.json"
}

if [[ -n "${STAGE}" ]]; then
    run_stage
else
    case "${1:-submit}" in
        submit)
            submit_workflow
            ;;
        *)
            echo "Usage: bash submit/submit_gex_grna_read_recovery.sh [submit]" >&2
            exit 2
            ;;
    esac
fi
