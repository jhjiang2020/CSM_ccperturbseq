#!/usr/bin/env bash
# UGER entry point for demultiplexing a GEX run with bcl2fastq2 v2.20.0.
#
#   bash submit/submit_gex_bcl2fastq.sh submit
#
# Three held stages run on worker nodes; nothing heavy runs on the login node.
#
#   probe  one tile, all four i7/i5 orientations, picks the one that assigns
#   demux  the full run with the chosen orientation
#   qc     read counts, mate-role verification, per-sample FASTQ manifests
#
# Internal stages are selected with CSM_DEMUX_STAGE and must not be invoked
# directly on a login node.

set -euo pipefail

# Unified optional uger: settings; CSM_RESOURCE_CONFIG can select another YAML.
source "$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/uger_common.sh"

PROJECT_DIR="${CSM_PROJECT_DIR:-/medpop/rgupta/Jiahao/TIMI/CSM_ccperturbseq}"
ACTION="${1:-submit}"
RUN_DIR="${CSM_DEMUX_RUN_DIR:-/medpop/rgupta/Jiahao/TIMI/GEX_rRNA/260806_M00622_0002_000000000-GY7KW}"
RUN_ID="${CSM_DEMUX_RUN_ID:-$(basename "${RUN_DIR}")}"
OUTPUT_DIR="${CSM_DEMUX_OUTPUT_DIR:-/medpop/rgupta/Jiahao/TIMI/GEX_rRNA/fastq/${RUN_ID}}"
WORK_DIR="${CSM_DEMUX_WORK_DIR:-${OUTPUT_DIR}/_demux}"
SAMPLES="${CSM_DEMUX_SAMPLES:-${PROJECT_DIR}/config/gex_rrna_protocol_test/samples.csv}"
AUDIT_CONFIG="${CSM_DEMUX_AUDIT_CONFIG:-${PROJECT_DIR}/config/gex_rrna_protocol_test/audit.yaml}"
MANIFEST_DIR="${CSM_DEMUX_MANIFEST_DIR:-${PROJECT_DIR}/config/gex_rrna_protocol_test/manifests}"
PROBE_DIR="${CSM_DEMUX_PROBE_DIR:-/broad/hptmp/jj/gex_rrna_protocol_test/index_probe}"
PROBE_TILE="${CSM_DEMUX_PROBE_TILE:-s_1_1101}"
BARCODE_MISMATCHES="${CSM_DEMUX_BARCODE_MISMATCHES:-1}"
LANE_ID="${CSM_DEMUX_LANE_ID:-${RUN_ID##*-}_L001}"
LOG_DIR="${CSM_DEMUX_LOG_DIR:-${OUTPUT_DIR}/logs}"
STAGE="${CSM_DEMUX_STAGE:-}"
SCRIPT_PATH="${PROJECT_DIR}/submit/submit_gex_bcl2fastq.sh"
ORIENTATIONS=(i7fwd_i5fwd i7fwd_i5rc i7rc_i5fwd i7rc_i5rc)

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
    ' "${AUDIT_CONFIG}")
    [[ -n "${conda_prefix}" ]]
    # shellcheck disable=SC1090
    source "${conda_prefix}/etc/profile.d/conda.sh"
    local conda_env
    conda_env=$(sed -n 's/^ *conda_env: *"\{0,1\}\([^"#]*\)"\{0,1\}.*/\1/p' "${AUDIT_CONFIG}" | head -1)
    [[ -n "${conda_env}" ]] || { echo 'Configure environment.conda_env' >&2; return 1; }
    conda activate "${conda_env}"
}

# bcl2fastq runs inside its own `use` environment in a subshell so that the
# dot-kit's PATH and library settings never leak into the conda environment the
# Python stages depend on.
#
# errexit is dropped while the dot-kit is loaded: sourcing useuse and running
# `use` both return nonzero on some worker nodes even when they succeed, which
# under `set -e` kills the job with no diagnostic at all. The real check is that
# bcl2fastq resolves afterwards.
run_bcl2fastq() {
    (
        set +eu
        # shellcheck disable=SC1091
        source /broad/software/scripts/useuse
        use .bcl2fastq2-v2.20.0
        set -eu
        if ! command -v bcl2fastq >/dev/null; then
            echo "bcl2fastq is not on PATH after 'use .bcl2fastq2-v2.20.0'" >&2
            exit 1
        fi
        echo "Using $(command -v bcl2fastq) ($(bcl2fastq --version 2>&1 | sed -n 2p))"
        bcl2fastq "$@"
    )
}

run_stage() {
    local threads orientation sheet selected first_sample r1 r2 mask
    activate_splitpipe
    cd "${PROJECT_DIR}"

    case "${STAGE}" in
        probe)
            threads="${NSLOTS:?UGER did not provide NSLOTS}"
            grep Cpus_allowed_list /proc/self/status
            # One cycle of each data read is enough to decide index assignment,
            # so the probe does not convert 300 cycles it will never read.
            mask=$(python scripts/gex_demux_qc.py bases-mask \
                --run-info "${RUN_DIR}/RunInfo.xml" --data-cycles 1)
            echo "Probe bases mask: ${mask}"
            rm -rf "${PROBE_DIR}"
            mkdir -p "${PROBE_DIR}" "${WORK_DIR}"
            for orientation in "${ORIENTATIONS[@]}"; do
                sheet="${PROBE_DIR}/${orientation}.csv"
                python scripts/gex_demux_qc.py write-samplesheet \
                    --samples "${SAMPLES}" \
                    --orientation "${orientation}" \
                    --output "${sheet}"
                echo "Probing ${orientation} on tile ${PROBE_TILE}"
                run_bcl2fastq \
                    --runfolder-dir "${RUN_DIR}" \
                    --output-dir "${PROBE_DIR}/${orientation}" \
                    --sample-sheet "${sheet}" \
                    --use-bases-mask "${mask}" \
                    --tiles "${PROBE_TILE}" \
                    --no-lane-splitting \
                    --barcode-mismatches "${BARCODE_MISMATCHES}" \
                    --minimum-trimmed-read-length 0 \
                    --mask-short-adapter-reads 0 \
                    -r 2 -w 2 -p "${threads}"
            done
            python scripts/gex_demux_qc.py choose-orientation \
                --probe-dir "${PROBE_DIR}" \
                --output "${WORK_DIR}/index_orientation.json"
            ;;
        demux)
            threads="${NSLOTS:?UGER did not provide NSLOTS}"
            grep Cpus_allowed_list /proc/self/status
            # Derived from RunInfo.xml rather than the instrument sample sheet,
            # which contradicts it with "[Reads] 151,151".
            mask=$(python scripts/gex_demux_qc.py bases-mask \
                --run-info "${RUN_DIR}/RunInfo.xml")
            echo "Bases mask: ${mask}"
            selected=$(python -c '
import json, sys
print(json.load(open(sys.argv[1]))["selected"])
' "${WORK_DIR}/index_orientation.json")
            echo "Demultiplexing with index orientation ${selected}"
            sheet="${WORK_DIR}/SampleSheet.used.csv"
            python scripts/gex_demux_qc.py write-samplesheet \
                --samples "${SAMPLES}" \
                --orientation "${selected}" \
                --output "${sheet}"
            mkdir -p "${OUTPUT_DIR}"
            # Both length options are zero because the audit preflight requires a
            # single R1 length and a single R2 length per FASTQ; any masking of
            # short reads would violate that invariant downstream.
            run_bcl2fastq \
                --runfolder-dir "${RUN_DIR}" \
                --output-dir "${OUTPUT_DIR}" \
                --sample-sheet "${sheet}" \
                --use-bases-mask "${mask}" \
                --no-lane-splitting \
                --barcode-mismatches "${BARCODE_MISMATCHES}" \
                --minimum-trimmed-read-length 0 \
                --mask-short-adapter-reads 0 \
                -r 2 -w 2 -p "${threads}"
            ;;
        qc)
            first_sample=$(awk -F, 'NR == 2 { print $1 }' "${SAMPLES}")
            [[ -n "${first_sample}" ]]
            r1=$(ls "${OUTPUT_DIR}/${first_sample}"_S*_R1_001.fastq.gz)
            r2=$(ls "${OUTPUT_DIR}/${first_sample}"_S*_R2_001.fastq.gz)
            python scripts/gex_demux_qc.py verify-read-roles \
                --config "${AUDIT_CONFIG}" \
                --r1 "${r1}" \
                --r2 "${r2}" \
                --output "${WORK_DIR}/read_roles.json"
            python scripts/gex_demux_qc.py qc \
                --samples "${SAMPLES}" \
                --stats-json "${OUTPUT_DIR}/Stats/Stats.json" \
                --fastq-dir "${OUTPUT_DIR}" \
                --manifest-dir "${MANIFEST_DIR}" \
                --output-dir "${WORK_DIR}" \
                --run-id "${RUN_ID}" \
                --lane-id "${LANE_ID}" \
                --read-roles "${WORK_DIR}/read_roles.json"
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
    # Every value here must be comma-free: qsub -v takes a comma-separated list,
    # so an embedded comma silently truncates the variable. The bases masks are
    # deliberately absent for that reason and are derived inside the stage.
    printf '%s' \
        "CSM_PROJECT_DIR=${PROJECT_DIR},CSM_RESOURCE_CONFIG=${CSM_RESOURCE_CONFIG:-},CSM_DEMUX_RUN_DIR=${RUN_DIR},CSM_DEMUX_RUN_ID=${RUN_ID},CSM_DEMUX_OUTPUT_DIR=${OUTPUT_DIR},CSM_DEMUX_WORK_DIR=${WORK_DIR},CSM_DEMUX_SAMPLES=${SAMPLES},CSM_DEMUX_AUDIT_CONFIG=${AUDIT_CONFIG},CSM_DEMUX_MANIFEST_DIR=${MANIFEST_DIR},CSM_DEMUX_PROBE_DIR=${PROBE_DIR},CSM_DEMUX_PROBE_TILE=${PROBE_TILE},CSM_DEMUX_BARCODE_MISMATCHES=${BARCODE_MISMATCHES},CSM_DEMUX_LANE_ID=${LANE_ID},CSM_DEMUX_LOG_DIR=${LOG_DIR}"
}

submit_chain() {
    local vars probe_spec probe_id demux_spec demux_id qc_spec
    [[ -d "${RUN_DIR}" ]]
    [[ -f "${SAMPLES}" ]]
    [[ -f "${AUDIT_CONFIG}" ]]
    [[ -s "${RUN_DIR}/RTAComplete.txt" ]]
    if [[ -s "${OUTPUT_DIR}/Stats/Stats.json" && "${CSM_DEMUX_ALLOW_OVERWRITE:-false}" != "true" ]]; then
        echo "Refusing to replace completed demux: ${OUTPUT_DIR}" >&2
        exit 2
    fi
    mkdir -p "${OUTPUT_DIR}" "${WORK_DIR}" "${LOG_DIR}"
    vars=$(common_qsub_vars)

    probe_spec=$(csm_qsub gex_demux_probe -terse -cwd -j y -o "${LOG_DIR}" \
        -N gex_demux_probe \
        -v "${vars},CSM_DEMUX_STAGE=probe" "${SCRIPT_PATH}")
    probe_id="${probe_spec%%.*}"
    demux_spec=$(csm_qsub gex_demux_run -terse -cwd -j y -o "${LOG_DIR}" \
        -N gex_demux_run \
        -hold_jid "${probe_id}" \
        -v "${vars},CSM_DEMUX_STAGE=demux" "${SCRIPT_PATH}")
    demux_id="${demux_spec%%.*}"
    qc_spec=$(csm_qsub gex_demux_qc -terse -cwd -j y -o "${LOG_DIR}" \
        -N gex_demux_qc \
        -hold_jid "${demux_id}" \
        -v "${vars},CSM_DEMUX_STAGE=qc" "${SCRIPT_PATH}")

    echo "probe=${probe_spec}"
    echo "demux=${demux_spec}"
    echo "qc=${qc_spec}"
}

if [[ -n "${STAGE}" ]]; then
    run_stage
else
    uger_init
    case "${ACTION}" in
        submit)
            submit_chain
            ;;
        *)
            echo "Usage: bash submit/submit_gex_bcl2fastq.sh submit" >&2
            exit 2
            ;;
    esac
fi
