#!/usr/bin/env bash
# UGER driver for the UMI/molecule census and saturation comparison.
#
#   bash submit/submit_gex_umi_saturation.sh submit
#
# Stages, all held in sequence:
#
#   count    array over every library in the library table
#   control  recounts a pilot library from a later block of its R2 file, so the
#            bounded-block shortcut used for the pilot is verified, not assumed
#   compare  matched-depth comparison, platform contrast, and report
#
# Internal stages are selected with CSM_UMI_STAGE and must not run on a login
# node.

set -euo pipefail

# Unified optional uger: settings; CSM_RESOURCE_CONFIG can select another YAML.
source "$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/uger_common.sh"

PROJECT_DIR="${CSM_PROJECT_DIR:-/medpop/rgupta/Jiahao/TIMI/CSM_ccperturbseq}"
ACTION="${1:-submit}"
CONFIG="${CSM_UMI_CONFIG:-${PROJECT_DIR}/config/gex_rrna_protocol_test/audit.yaml}"
LIBRARIES="${CSM_UMI_LIBRARIES:-${PROJECT_DIR}/config/gex_rrna_protocol_test/umi_libraries.csv}"
UMI_ROOT="${CSM_UMI_ROOT:-${PROJECT_DIR}/output/gex_umi_saturation}"
ASSET_DIR="${CSM_UMI_ASSET_DIR:-${PROJECT_DIR}/docs/assets/gex_umi_saturation}"
REPORT_PATH="${CSM_UMI_REPORT_PATH:-${PROJECT_DIR}/docs/GEX_UMI_SATURATION_REPORT.md}"
# Every library is decoded with one barcode layout: that of this config library
# (libraries[].sublibrary_name of CONFIG). Its sample wells come from the
# config (barcode_layout block or the legacy splitpipe.sample_wells, A1-B12 in
# the default config), so the decode is identical across the comparison.
LAYOUT_LIBRARY="${CSM_UMI_LAYOUT_LIBRARY:-GEX_5C}"
MATCHED_DEPTH="${CSM_UMI_MATCHED_DEPTH:-500000}"
PROJECTION_DEPTH="${CSM_UMI_PROJECTION_DEPTH:-450000000}"
# Contiguity control: recount this pilot library from a block starting deep
# inside the file and require it to match the leading block.
CONTROL_LIBRARY="${CSM_UMI_CONTROL_LIBRARY:-C1}"
CONTROL_OFFSET="${CSM_UMI_CONTROL_OFFSET:-20000000}"
CONTROL_LIMIT="${CSM_UMI_CONTROL_LIMIT:-1000000}"
CONTROL_LABEL="${CSM_UMI_CONTROL_LABEL:-C1_offset_block}"
LOG_DIR="${CSM_UMI_LOG_DIR:-${UMI_ROOT}/logs}"
STAGE="${CSM_UMI_STAGE:-}"
SCRIPT_PATH="${PROJECT_DIR}/submit/submit_gex_umi_saturation.sh"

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
    awk 'NR > 1 && NF { count++ } END { print count + 0 }' "${LIBRARIES}"
}

library_field() {
    # library_field <row-index-1-based> <column-name>
    awk -F, -v want="$1" -v name="$2" '
        NR == 1 {
            for (i = 1; i <= NF; i++) if ($i == name) column = i
            next
        }
        NF { row++ }
        row == want { print $column; exit }
    ' "${LIBRARIES}"
}

# The barcode-combination calibration must cover exactly the block being
# counted. Left unbounded it would stream a pilot library's full 452M-record R2
# file to calibrate a 1M-record count, which costs hours and tens of gigabytes.
#
# Assigns calibration_start/calibration_end in the caller's scope rather than
# printing them: reading a value back through `read` from a command
# substitution returns nonzero at EOF, which under errexit kills the job before
# it logs anything at all.
set_calibration_bounds() {
    local record_start="$1" record_limit="$2"
    calibration_start="${record_start}"
    if [[ "${record_limit}" -gt 0 ]]; then
        calibration_end=$((record_start + record_limit))
    else
        calibration_end=0
    fi
}

run_stage() {
    local task_id library platform cohort manifest record_start record_limit
    local calibration_start calibration_end
    activate_splitpipe
    cd "${PROJECT_DIR}"
    # Molecule identity is a salted string hash; without a pinned seed the same
    # library would produce different molecule counts between runs.
    export PYTHONHASHSEED=0

    case "${STAGE}" in
        count)
            task_id="${SGE_TASK_ID:?Run as a UGER array task}"
            library=$(library_field "${task_id}" library)
            platform=$(library_field "${task_id}" platform)
            cohort=$(library_field "${task_id}" cohort)
            manifest=$(library_field "${task_id}" fastq_manifest)
            record_start=$(library_field "${task_id}" record_start)
            record_limit=$(library_field "${task_id}" record_limit)
            set_calibration_bounds "${record_start}" "${record_limit}"
            echo "Counting ${library} (${platform}, ${cohort});" \
                "calibration ${calibration_start}-${calibration_end}"
            python scripts/gex_umi_saturation.py count \
                --config "${CONFIG}" \
                --library "${library}" \
                --fastq-manifest "${manifest}" \
                --output-dir "${UMI_ROOT}" \
                --layout-library "${LAYOUT_LIBRARY}" \
                --platform "${platform}" \
                --cohort "${cohort}" \
                --record-start "${record_start}" \
                --record-limit "${record_limit}" \
                --calibration-start "${calibration_start}" \
                --calibration-end "${calibration_end}"
            ;;
        control)
            manifest=$(awk -F, -v want="${CONTROL_LIBRARY}" '
                NR == 1 {
                    for (i = 1; i <= NF; i++) {
                        if ($i == "library") key = i
                        if ($i == "fastq_manifest") value = i
                    }
                    next
                }
                $key == want { print $value; exit }
            ' "${LIBRARIES}")
            [[ -n "${manifest}" ]]
            set_calibration_bounds "${CONTROL_OFFSET}" "${CONTROL_LIMIT}"
            echo "Contiguity control: ${CONTROL_LIBRARY} from record ${CONTROL_OFFSET}"
            python scripts/gex_umi_saturation.py count \
                --config "${CONFIG}" \
                --library "${CONTROL_LABEL}" \
                --fastq-manifest "${manifest}" \
                --output-dir "${UMI_ROOT}" \
                --layout-library "${LAYOUT_LIBRARY}" \
                --platform NovaSeq \
                --cohort contiguity_control \
                --record-start "${CONTROL_OFFSET}" \
                --record-limit "${CONTROL_LIMIT}" \
                --calibration-start "${calibration_start}" \
                --calibration-end "${calibration_end}"
            python scripts/gex_umi_saturation.py contiguity-control \
                --umi-root "${UMI_ROOT}" \
                --prefix-library "${CONTROL_LIBRARY}" \
                --offset-library "${CONTROL_LABEL}" \
                --output "${UMI_ROOT}/contiguity_control.json"
            ;;
        compare)
            python -m unittest tests.test_gex_umi_saturation
            python scripts/gex_umi_saturation.py compare \
                --libraries "${LIBRARIES}" \
                --umi-root "${UMI_ROOT}" \
                --asset-dir "${ASSET_DIR}" \
                --report-path "${REPORT_PATH}" \
                --matched-depth "${MATCHED_DEPTH}" \
                --projection-depth "${PROJECTION_DEPTH}" \
                --contiguity-control "${UMI_ROOT}/contiguity_control.json" \
                --force
            test -s "${ASSET_DIR}/umi_saturation_validation.json"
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
        "CSM_PROJECT_DIR=${PROJECT_DIR},CSM_RESOURCE_CONFIG=${CSM_RESOURCE_CONFIG:-},CSM_UMI_CONFIG=${CONFIG},CSM_UMI_LIBRARIES=${LIBRARIES},CSM_UMI_ROOT=${UMI_ROOT},CSM_UMI_ASSET_DIR=${ASSET_DIR},CSM_UMI_REPORT_PATH=${REPORT_PATH},CSM_UMI_LAYOUT_LIBRARY=${LAYOUT_LIBRARY},CSM_UMI_MATCHED_DEPTH=${MATCHED_DEPTH},CSM_UMI_PROJECTION_DEPTH=${PROJECTION_DEPTH},CSM_UMI_CONTROL_LIBRARY=${CONTROL_LIBRARY},CSM_UMI_CONTROL_OFFSET=${CONTROL_OFFSET},CSM_UMI_CONTROL_LIMIT=${CONTROL_LIMIT},CSM_UMI_CONTROL_LABEL=${CONTROL_LABEL},CSM_UMI_LOG_DIR=${LOG_DIR}"
}

submit_all() {
    local vars count_spec count_id control_spec control_id compare_spec libraries
    [[ -f "${CONFIG}" ]]
    [[ -f "${LIBRARIES}" ]]
    libraries=$(library_count)
    [[ "${libraries}" -gt 0 ]]
    mkdir -p "${UMI_ROOT}" "${LOG_DIR}"
    vars=$(common_qsub_vars)

    count_spec=$(csm_qsub gex_umi_count -terse -cwd -j y -o "${LOG_DIR}" \
        -N gex_umi_count \
        -t "1-${libraries}" \
        -v "${vars},CSM_UMI_STAGE=count" "${SCRIPT_PATH}")
    count_id="${count_spec%%.*}"
    control_spec=$(csm_qsub gex_umi_control -terse -cwd -j y -o "${LOG_DIR}" \
        -N gex_umi_control \
        -hold_jid "${count_id}" \
        -v "${vars},CSM_UMI_STAGE=control" "${SCRIPT_PATH}")
    control_id="${control_spec%%.*}"
    compare_spec=$(csm_qsub gex_umi_compare -terse -cwd -j y -o "${LOG_DIR}" \
        -N gex_umi_compare \
        -hold_jid "${control_id}" \
        -v "${vars},CSM_UMI_STAGE=compare" "${SCRIPT_PATH}")

    echo "count=${count_spec}"
    echo "control=${control_spec}"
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
            echo "Usage: bash submit/submit_gex_umi_saturation.sh submit" >&2
            exit 2
            ;;
    esac
fi
