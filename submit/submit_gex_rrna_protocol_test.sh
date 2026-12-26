#!/usr/bin/env bash
# Driver for the eight-sample GEX rRNA protocol test.
#
#   bash submit/submit_gex_rrna_protocol_test.sh submit
#
# Each sample is audited by the existing manifest chain in
# submit/submit_gex_rrna_audit.sh; this only supplies per-sample environment and
# holds a final comparison job on all eight chains. Requires that
# submit/submit_gex_bcl2fastq.sh has already written the per-sample FASTQ
# manifests.

set -euo pipefail

# Unified optional uger: settings; CSM_RESOURCE_CONFIG can select another YAML.
source "$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/uger_common.sh"

PROJECT_DIR="${CSM_PROJECT_DIR:-/medpop/rgupta/Jiahao/TIMI/CSM_ccperturbseq}"
ACTION="${1:-submit}"
RUN_ID="${CSM_PROTOCOL_RUN_ID:-260806_M00622_0002_000000000-GY7KW}"
SAMPLES="${CSM_PROTOCOL_SAMPLES:-${PROJECT_DIR}/config/gex_rrna_protocol_test/samples.csv}"
CONFIG="${CSM_PROTOCOL_CONFIG:-${PROJECT_DIR}/config/gex_rrna_protocol_test/audit.yaml}"
MANIFEST_DIR="${CSM_PROTOCOL_MANIFEST_DIR:-${PROJECT_DIR}/config/gex_rrna_protocol_test/manifests}"
AUDIT_BASE="${CSM_PROTOCOL_AUDIT_BASE:-${PROJECT_DIR}/output/gex_rrna_protocol_test}"
REFERENCE_DIR="${CSM_PROTOCOL_REFERENCE_DIR:-${PROJECT_DIR}/output/pilot_4_sublib_audit/rrna_barcode_diagnostic/reference}"
SCRATCH_BASE="${CSM_PROTOCOL_SCRATCH_BASE:-/broad/hptmp/jj/gex_rrna_protocol_test}"
DEMUX_QC="${CSM_PROTOCOL_DEMUX_QC:-/medpop/rgupta/Jiahao/TIMI/GEX_rRNA/fastq/${RUN_ID}/_demux/demux_qc.json}"
ASSET_DIR="${CSM_PROTOCOL_ASSET_DIR:-${PROJECT_DIR}/docs/assets/gex_rrna_protocol_test}"
REPORT_PATH="${CSM_PROTOCOL_REPORT_PATH:-${PROJECT_DIR}/docs/GEX_RRNA_PROTOCOL_TEST_REPORT.md}"
BASELINE_CONDITION="${CSM_PROTOCOL_BASELINE_CONDITION:-C}"
LOG_DIR="${CSM_PROTOCOL_LOG_DIR:-${AUDIT_BASE}/logs}"
STAGE="${CSM_PROTOCOL_STAGE:-}"
SCRIPT_PATH="${PROJECT_DIR}/submit/submit_gex_rrna_protocol_test.sh"
AUDIT_SCRIPT="${PROJECT_DIR}/submit/submit_gex_rrna_audit.sh"

sample_ids() {
    awk -F, 'NR > 1 && NF { print $1 }' "${SAMPLES}"
}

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

run_stage() {
    local -a compare_args
    activate_splitpipe
    cd "${PROJECT_DIR}"

    case "${STAGE}" in
        compare)
            python -m unittest tests.test_gex_rrna_protocol_compare
            compare_args=(
                --samples "${SAMPLES}"
                --audit-root "${AUDIT_BASE}"
                --asset-dir "${ASSET_DIR}"
                --report-path "${REPORT_PATH}"
                --run-id "${RUN_ID}"
                --baseline-condition "${BASELINE_CONDITION}"
                --demux-qc "${DEMUX_QC}"
                --force
            )
            python scripts/gex_rrna_protocol_compare.py "${compare_args[@]}"
            test -s "${ASSET_DIR}/comparison_validation.json"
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

submit_all() {
    local sample manifest audit_root finalize_spec finalize_id
    local holds compare_spec
    [[ -f "${SAMPLES}" ]]
    [[ -f "${CONFIG}" ]]
    [[ -f "${REFERENCE_DIR}/reference_manifest.json" ]]
    mkdir -p "${AUDIT_BASE}" "${LOG_DIR}"
    holds=""

    for sample in $(sample_ids); do
        manifest="${MANIFEST_DIR}/${sample}.csv"
        if [[ ! -f "${manifest}" ]]; then
            echo "Missing FASTQ manifest: ${manifest}" >&2
            echo "Run submit/submit_gex_bcl2fastq.sh first." >&2
            exit 2
        fi
        audit_root="${AUDIT_BASE}/${sample}"
        echo "Submitting audit chain for ${sample}"
        finalize_spec=$(
            CSM_PROJECT_DIR="${PROJECT_DIR}" \
            CSM_RRNA_PROJECT="${sample}" \
            CSM_RRNA_LIBRARY="${sample}" \
            CSM_RRNA_CONFIG="${CONFIG}" \
            CSM_RRNA_FASTQ_MANIFEST="${manifest}" \
            CSM_RRNA_AUDIT_ROOT="${audit_root}" \
            CSM_RRNA_REFERENCE_DIR="${REFERENCE_DIR}" \
            CSM_RRNA_SCRATCH_ROOT="${SCRATCH_BASE}/${sample}" \
            CSM_RRNA_LOG_DIR="${audit_root}/logs" \
            CSM_RRNA_SAMPLE_WELLS="A1-B12" \
            CSM_RRNA_EXPECTED_R1_LENGTH=150 \
            CSM_RRNA_EXPECTED_R2_LENGTH=150 \
            CSM_RRNA_R2_MODE="enabled" \
            CSM_RRNA_OVERLAP_MODE="enabled" \
            CSM_RRNA_EXPECTED_KIT="WT" \
            CSM_RRNA_EXPECTED_SAMPLE_WELLS=24 \
            CSM_RRNA_FINALIZE_TITLE_MODE="project" \
            CSM_RRNA_CALIBRATION_START=0 \
            CSM_RRNA_CALIBRATION_END=0 \
            CSM_RRNA_VALID_R2_MODULUS=1 \
            CSM_RRNA_QUALITY_MODULUS=1 \
            CSM_RRNA_RECONCILIATION_MODULUS=1 \
            CSM_RRNA_OVERLAP_MODULUS=1 \
            CSM_RRNA_ALLOW_OVERWRITE="${CSM_PROTOCOL_ALLOW_OVERWRITE:-false}" \
            bash "${AUDIT_SCRIPT}" submit manifest | sed -n 's/^finalize=//p'
        )
        [[ -n "${finalize_spec}" ]]
        finalize_id="${finalize_spec%%.*}"
        holds="${holds:+${holds},}${finalize_id}"
        echo "  ${sample} finalize=${finalize_spec}"
    done

    compare_spec=$(csm_qsub gex_rrna_compare -terse -cwd -j y -o "${LOG_DIR}" \
        -N gex_rrna_compare \
        -hold_jid "${holds}" \
        -v "CSM_PROJECT_DIR=${PROJECT_DIR},CSM_RESOURCE_CONFIG=${CSM_RESOURCE_CONFIG:-},CSM_PROTOCOL_RUN_ID=${RUN_ID},CSM_PROTOCOL_SAMPLES=${SAMPLES},CSM_PROTOCOL_CONFIG=${CONFIG},CSM_PROTOCOL_AUDIT_BASE=${AUDIT_BASE},CSM_PROTOCOL_ASSET_DIR=${ASSET_DIR},CSM_PROTOCOL_REPORT_PATH=${REPORT_PATH},CSM_PROTOCOL_BASELINE_CONDITION=${BASELINE_CONDITION},CSM_PROTOCOL_DEMUX_QC=${DEMUX_QC},CSM_PROTOCOL_LOG_DIR=${LOG_DIR},CSM_PROTOCOL_STAGE=compare" \
        "${SCRIPT_PATH}")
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
            echo "Usage: bash submit/submit_gex_rrna_protocol_test.sh submit" >&2
            exit 2
            ;;
    esac
fi
