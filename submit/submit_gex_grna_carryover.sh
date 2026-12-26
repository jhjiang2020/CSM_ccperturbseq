#!/usr/bin/env bash
# UGER driver for the gRNA carry-over rate comparison.
#
#   bash submit/submit_gex_grna_carryover.sh submit
#
# Reuses the library table from the UMI saturation analysis, so the revised
# protocol and the pilot are scanned over the same blocks with the same code.
#
#   scan     array over every library in the table
#   compare  pooled rates, rate ratio with interval, detection floor, report

set -euo pipefail

# Unified optional uger: settings; CSM_RESOURCE_CONFIG can select another YAML.
source "$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/uger_common.sh"

PROJECT_DIR="${CSM_PROJECT_DIR:-/medpop/rgupta/Jiahao/TIMI/CSM_ccperturbseq}"
ACTION="${1:-submit}"
QC_CONFIG="${CSM_CARRYOVER_QC_CONFIG:-${PROJECT_DIR}/qc_config_gex_grna_contamination.yaml}"
LIBRARIES="${CSM_CARRYOVER_LIBRARIES:-${PROJECT_DIR}/config/gex_rrna_protocol_test/umi_libraries.csv}"
SCAN_ROOT="${CSM_CARRYOVER_ROOT:-${PROJECT_DIR}/output/gex_grna_carryover}"
ASSET_DIR="${CSM_CARRYOVER_ASSET_DIR:-${PROJECT_DIR}/docs/assets/gex_grna_carryover}"
REPORT_PATH="${CSM_CARRYOVER_REPORT_PATH:-${PROJECT_DIR}/docs/GEX_GRNA_CARRYOVER_REPORT.md}"
LOG_DIR="${CSM_CARRYOVER_LOG_DIR:-${SCAN_ROOT}/logs}"
STAGE="${CSM_CARRYOVER_STAGE:-}"
SCRIPT_PATH="${PROJECT_DIR}/submit/submit_gex_grna_carryover.sh"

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
    ' "${PROJECT_DIR}/config.yaml")
    [[ -n "${conda_prefix}" ]]
    # shellcheck disable=SC1090
    source "${conda_prefix}/etc/profile.d/conda.sh"
    local conda_env
    conda_env=$(sed -n 's/^ *conda_env: *"\{0,1\}\([^"#]*\)"\{0,1\}.*/\1/p' "${PROJECT_DIR}/config.yaml" | head -1)
    [[ -n "${conda_env}" ]] || { echo 'Configure environment.conda_env' >&2; return 1; }
    conda activate "${conda_env}"
}

library_count() {
    awk 'NR > 1 && NF { count++ } END { print count + 0 }' "${LIBRARIES}"
}

library_field() {
    awk -F, -v want="$1" -v name="$2" '
        NR == 1 {
            for (i = 1; i <= NF; i++) if ($i == name) column = i
            next
        }
        NF { row++ }
        row == want { print $column; exit }
    ' "${LIBRARIES}"
}

run_stage() {
    local task_id library platform cohort manifest record_start record_limit
    activate_splitpipe
    cd "${PROJECT_DIR}"

    case "${STAGE}" in
        scan)
            task_id="${SGE_TASK_ID:?Run as a UGER array task}"
            library=$(library_field "${task_id}" library)
            platform=$(library_field "${task_id}" platform)
            cohort=$(library_field "${task_id}" cohort)
            manifest=$(library_field "${task_id}" fastq_manifest)
            record_start=$(library_field "${task_id}" record_start)
            record_limit=$(library_field "${task_id}" record_limit)
            echo "Scanning ${library} (${platform}, ${cohort})"
            python scripts/gex_grna_carryover_rate.py scan \
                --qc-config "${QC_CONFIG}" \
                --library "${library}" \
                --fastq-manifest "${manifest}" \
                --output-dir "${SCAN_ROOT}" \
                --platform "${platform}" \
                --cohort "${cohort}" \
                --record-start "${record_start}" \
                --record-limit "${record_limit}"
            ;;
        compare)
            python -m unittest tests.test_gex_grna_carryover_rate
            python scripts/gex_grna_carryover_rate.py compare \
                --libraries "${LIBRARIES}" \
                --scan-root "${SCAN_ROOT}" \
                --asset-dir "${ASSET_DIR}" \
                --report-path "${REPORT_PATH}" \
                --force
            test -s "${ASSET_DIR}/grna_carryover_comparison.json"
            ;;
        *)
            echo "Unknown internal stage: ${STAGE}" >&2
            exit 2
            ;;
    esac
}

uger_init() {
    set +u
    # shellcheck disable=SC1091
    source /broad/software/scripts/useuse
    set -u
    reuse -q UGER || true
    command -v qsub >/dev/null
}

common_qsub_vars() {
    # Comma-free values only: qsub -v takes a comma-separated list.
    printf '%s' \
        "CSM_PROJECT_DIR=${PROJECT_DIR},CSM_RESOURCE_CONFIG=${CSM_RESOURCE_CONFIG:-},CSM_CARRYOVER_QC_CONFIG=${QC_CONFIG},CSM_CARRYOVER_LIBRARIES=${LIBRARIES},CSM_CARRYOVER_ROOT=${SCAN_ROOT},CSM_CARRYOVER_ASSET_DIR=${ASSET_DIR},CSM_CARRYOVER_REPORT_PATH=${REPORT_PATH},CSM_CARRYOVER_LOG_DIR=${LOG_DIR}"
}

submit_all() {
    local vars libraries scan_spec scan_id compare_spec
    [[ -f "${QC_CONFIG}" ]]
    [[ -f "${LIBRARIES}" ]]
    libraries=$(library_count)
    [[ "${libraries}" -gt 0 ]]
    mkdir -p "${SCAN_ROOT}" "${LOG_DIR}"
    vars=$(common_qsub_vars)

    scan_spec=$(csm_qsub gex_carryover_scan -terse -cwd -j y -o "${LOG_DIR}" \
        -N gex_carryover_scan \
        -t "1-${libraries}" \
        -v "${vars},CSM_CARRYOVER_STAGE=scan" "${SCRIPT_PATH}")
    scan_id="${scan_spec%%.*}"
    compare_spec=$(csm_qsub gex_carryover_compare -terse -cwd -j y -o "${LOG_DIR}" \
        -N gex_carryover_compare \
        -hold_jid "${scan_id}" \
        -v "${vars},CSM_CARRYOVER_STAGE=compare" "${SCRIPT_PATH}")

    echo "scan=${scan_spec}"
    echo "compare=${compare_spec}"
}

if [[ -n "${STAGE}" ]]; then
    run_stage
else
    uger_init
    case "${ACTION}" in
        submit)
            submit_all
            ;;
        *)
            echo "Usage: bash submit/submit_gex_grna_carryover.sh submit" >&2
            exit 2
            ;;
    esac
fi
