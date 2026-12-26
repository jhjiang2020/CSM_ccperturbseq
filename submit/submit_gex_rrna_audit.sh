#!/usr/bin/env bash
# Unified UGER entry point for full-census GEX rRNA/barcode audits.
#
# Pilot C1/C2/T1/T2:
#   bash submit/submit_gex_rrna_audit.sh submit pilot
#
# Manifest-driven external library (for example THP_1_sublib11):
#   CSM_RRNA_PROJECT=THP_1_sublib11 \
#   CSM_RRNA_LIBRARY=THP_1_sublib11 \
#   CSM_RRNA_CONFIG=config/THP_1_sublib11_rrna_audit.yaml \
#   CSM_RRNA_FASTQ_MANIFEST=config/THP_1_sublib11_fastq_manifest.csv \
#   bash submit/submit_gex_rrna_audit.sh submit manifest
#
# Heavy FASTQ work is always submitted through qsub. Internal stages are selected
# with CSM_RRNA_STAGE and should not be invoked on a login node.

set -euo pipefail

# CSM_RRNA_SAMPLE_WELLS was retired with the Parse barcode path: sample wells
# now come only from the config. Refuse a stale export rather than ignore it.
if [[ -n "${CSM_RRNA_SAMPLE_WELLS+x}" ]]; then
    echo "ERROR: CSM_RRNA_SAMPLE_WELLS is no longer read. Sample wells come from" \
        "barcode_layout.samples (or the legacy splitpipe.sample_wells) of" \
        "CSM_RRNA_CONFIG (${CSM_RRNA_CONFIG:-config.yaml}); set them there and" \
        "unset CSM_RRNA_SAMPLE_WELLS." >&2
    exit 2
fi

# Unified optional uger: settings; CSM_RESOURCE_CONFIG can select another YAML.
source "$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/uger_common.sh"

PROJECT_DIR="${CSM_PROJECT_DIR:-/medpop/rgupta/Jiahao/TIMI/CSM_ccperturbseq}"
ACTION="${1:-submit}"
PROFILE="${2:-${CSM_RRNA_PROFILE:-pilot}}"
CONFIG="${CSM_RRNA_CONFIG:-${CSM_PILOT_AUDIT_CONFIG:-${PROJECT_DIR}/config.yaml}}"
PROJECT="${CSM_RRNA_PROJECT:-pilot_4_sublib}"
LIBRARY="${CSM_RRNA_LIBRARY:-}"
AUDIT_ROOT="${CSM_RRNA_AUDIT_ROOT:-${PROJECT_DIR}/output/pilot_4_sublib_audit/rrna_barcode_diagnostic}"
REFERENCE_DIR="${CSM_RRNA_REFERENCE_DIR:-${PROJECT_DIR}/output/pilot_4_sublib_audit/rrna_barcode_diagnostic/reference}"
SCRATCH_ROOT="${CSM_RRNA_SCRATCH_ROOT:-/broad/hptmp/jj/${PROJECT}_rrna}"
FASTQ_MANIFEST="${CSM_RRNA_FASTQ_MANIFEST:-}"
# Barcode whitelists, read structure and sample wells come from the barcode
# layout of CONFIG (barcode_layout block, or the legacy splitpipe.kit,
# splitpipe.chemistry and splitpipe.sample_wells keys); no Parse install is read.
EXPECTED_R1_LENGTH="${CSM_RRNA_EXPECTED_R1_LENGTH:-54}"
EXPECTED_R2_LENGTH="${CSM_RRNA_EXPECTED_R2_LENGTH:-61}"
MINIMUM_R1_LENGTH="${CSM_RRNA_MINIMUM_R1_LENGTH:-45}"
R2_RRNA_MODE="${CSM_RRNA_R2_MODE:-disabled-short-read}"
OVERLAP_MODE="${CSM_RRNA_OVERLAP_MODE:-disabled}"
# Diagnostic sub-sampling. The defaults are sized for 400M+ pair production
# sublibraries; a small library (for example a MiSeq protocol test) should set
# every modulus to 1 so the diagnostics are a full census rather than a handful
# of reads.
VALID_R2_MODULUS="${CSM_RRNA_VALID_R2_MODULUS:-200}"
QUALITY_MODULUS="${CSM_RRNA_QUALITY_MODULUS:-1000}"
RECONCILIATION_MODULUS="${CSM_RRNA_RECONCILIATION_MODULUS:-500}"
OVERLAP_MODULUS="${CSM_RRNA_OVERLAP_MODULUS:-10000}"
# Barcode-combination calibration window. An end of 0 reads to the end of the
# library, which is required below the 4,000,000-record pilot default depth.
CALIBRATION_START="${CSM_RRNA_CALIBRATION_START:-3000000}"
CALIBRATION_END="${CSM_RRNA_CALIBRATION_END:-4000000}"
# Contract the finalizer asserts the completed audit against.
EXPECTED_KIT="${CSM_RRNA_EXPECTED_KIT:-WT_mega}"
EXPECTED_SAMPLE_WELLS="${CSM_RRNA_EXPECTED_SAMPLE_WELLS:-96}"
# "default" keeps the historical THP-1 report heading; "project" derives the
# heading from the project name. The title is never routed through qsub -v,
# whose value list is comma separated.
FINALIZE_TITLE_MODE="${CSM_RRNA_FINALIZE_TITLE_MODE:-default}"
LOG_DIR="${CSM_RRNA_LOG_DIR:-${AUDIT_ROOT}/logs}"
STAGE="${CSM_RRNA_STAGE:-}"
SCRIPT_PATH="${PROJECT_DIR}/submit/submit_gex_rrna_audit.sh"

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

manifest_pair_count() {
    awk 'NR > 1 && NF { count++ } END { print count + 0 }' "${FASTQ_MANIFEST}"
}

run_stage() {
    local threads task_id audit_library source_dir gencode_gtf download
    local pair_count
    local -a finalize_args
    activate_splitpipe
    cd "${PROJECT_DIR}"

    case "${STAGE}" in
        reference)
            threads="${NSLOTS:?UGER did not provide NSLOTS}"
            source_dir="${REFERENCE_DIR}/sources"
            gencode_gtf="${source_dir}/gencode.v44.primary_assembly.annotation.gtf.gz"
            mkdir -p "${source_dir}"
            if [[ ! -s "${gencode_gtf}" ]]; then
                download="${gencode_gtf}.download"
                curl --fail --location --retry 5 --retry-delay 10 \
                    "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_44/gencode.v44.primary_assembly.annotation.gtf.gz" \
                    --output "${download}"
                gzip -t "${download}"
                mv "${download}" "${gencode_gtf}"
            fi
            if [[ -s "${REFERENCE_DIR}/star/Genome" && -s "${REFERENCE_DIR}/reference_manifest.json" ]]; then
                echo "Pinned rRNA reference already exists: ${REFERENCE_DIR}"
                exit 0
            fi
            command -v STAR >/dev/null
            python scripts/rrna_barcode_diagnostic.py prepare-reference \
                --config "${CONFIG}" \
                --gencode-gtf "${gencode_gtf}" \
                --reference-dir "${REFERENCE_DIR}" \
                --star "$(command -v STAR)" \
                --threads "${threads}" \
                --force
            ;;
        pilot-full)
            task_id="${SGE_TASK_ID:?Run as a UGER array task}"
            threads="${NSLOTS:?UGER did not provide NSLOTS}"
            audit_library=$(library_for_index "$((task_id - 1))")
            command -v STAR >/dev/null
            export PYTHONHASHSEED=0
            echo "Pilot full-rRNA task ${task_id}: ${audit_library}; slots=${threads}"
            grep Cpus_allowed_list /proc/self/status
            python scripts/rrna_barcode_diagnostic.py full-audit \
                --config "${CONFIG}" \
                --library "${audit_library}" \
                --reference-dir "${REFERENCE_DIR}" \
                --output-dir "${AUDIT_ROOT}" \
                --scratch-dir "${SCRATCH_ROOT}" \
                --threads "${threads}" \
                --valid-r2-sample-modulus 200 \
                --force
            ;;
        pilot-aggregate)
            python scripts/rrna_barcode_diagnostic.py aggregate \
                --output-dir "${AUDIT_ROOT}" \
                --asset-dir "${PROJECT_DIR}/docs/assets/pilot_4_sublib_audit" \
                --report-path "${PROJECT_DIR}/docs/PILOT_4_SUBLIB_TECHNICAL_AUDIT.md" \
                --library-metrics "${PROJECT_DIR}/docs/assets/pilot_4_sublib_audit/library_metrics.csv" \
                --downsampling-dir "${PROJECT_DIR}/docs/assets/pilot_4_sublib_audit/downsampling"
            python scripts/rrna_barcode_diagnostic.py validate \
                --output-dir "${AUDIT_ROOT}" \
                --asset-dir "${PROJECT_DIR}/docs/assets/pilot_4_sublib_audit" \
                --report-path "${PROJECT_DIR}/docs/PILOT_4_SUBLIB_TECHNICAL_AUDIT.md"
            ;;
        pilot-census)
            python scripts/rrna_barcode_diagnostic.py census-report \
                --aggregate-dir "${AUDIT_ROOT}/aggregate" \
                --library-dir "${AUDIT_ROOT}" \
                --report-path "${PROJECT_DIR}/docs/PILOT_4_SUBLIB_RRNA_BARCODE_REPORT.md" \
                --force
            test -s "${AUDIT_ROOT}/aggregate/census_validation.json"
            test -s "${AUDIT_ROOT}/aggregate/probe_capture_comparison.csv"
            ;;
        manifest-validate)
            python -m unittest \
                tests.test_barcode_rejection_qc \
                tests.test_external_rrna_audit \
                tests.test_gex_demux_qc \
                tests.test_rrna_barcode_diagnostic \
                tests.test_rrna_calibration_window
            python - "${CONFIG}" "${AUDIT_ROOT}/code_validation.json" \
                "${LIBRARY}" <<'PY'
import json
import sys
from pathlib import Path

import scripts.barcode_rejection_qc as barcode_qc

config_path, destination, library = sys.argv[1:]
config = barcode_qc.load_audit_config(Path(config_path))
layout = barcode_qc.config_layout(config, config_path, library)
kit, chemistry = barcode_qc.layout_labels(config, config_path, layout)
contract = barcode_qc.audit_whitelist(layout, kit=kit, chemistry=chemistry)
counts = {
    str(round_number): int(
        (contract.barcode_table["bc_round"] == round_number).sum()
    )
    for round_number in (1, 2, 3)
}
payload = {
    "validated": True,
    "library": library,
    "kit": kit,
    "chemistry": chemistry,
    "sample_well_range": barcode_qc.legacy_sample_well_spec(config, config_path),
    "physical_sample_wells": len(contract.sample_wells),
    "allowed_bc1_winds": len(contract.allowed_bc1_winds),
    "round_sequence_counts": counts,
    "contract_sha256": contract.artifact_sha256,
}
path = Path(destination)
path.parent.mkdir(parents=True, exist_ok=True)
path.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
PY
            ;;
        manifest-preflight)
            task_id="${SGE_TASK_ID:?Run as a UGER array task}"
            threads="${NSLOTS:?UGER did not provide NSLOTS}"
            grep Cpus_allowed_list /proc/self/status
            python scripts/external_rrna_audit.py preflight-fastq \
                --fastq-manifest "${FASTQ_MANIFEST}" \
                --task-index "${task_id}" \
                --output-dir "${AUDIT_ROOT}/preflight" \
                --threads "${threads}" \
                --expected-r1-length "${EXPECTED_R1_LENGTH}" \
                --expected-r2-length "${EXPECTED_R2_LENGTH}"
            ;;
        manifest-preaggregate)
            pair_count=$(manifest_pair_count)
            python scripts/external_rrna_audit.py aggregate-preflight \
                --project "${PROJECT}" \
                --fastq-manifest "${FASTQ_MANIFEST}" \
                --preflight-dir "${AUDIT_ROOT}/preflight" \
                --output-dir "${AUDIT_ROOT}" \
                --expected-pairs "${pair_count}" \
                --expected-r1-length "${EXPECTED_R1_LENGTH}" \
                --expected-r2-length "${EXPECTED_R2_LENGTH}"
            ;;
        manifest-full)
            threads="${NSLOTS:?UGER did not provide NSLOTS}"
            command -v STAR >/dev/null
            export PYTHONHASHSEED=0
            mkdir -p "${SCRATCH_ROOT}"
            grep Cpus_allowed_list /proc/self/status
            python scripts/rrna_barcode_diagnostic.py full-audit \
                --config "${CONFIG}" \
                --library "${LIBRARY}" \
                --fastq-manifest "${FASTQ_MANIFEST}" \
                --expected-records-manifest "${AUDIT_ROOT}/fastq_summary.json" \
                --barcode-contract-mode config \
                --reference-dir "${REFERENCE_DIR}" \
                --output-dir "${AUDIT_ROOT}" \
                --direct-output \
                --scratch-dir "${SCRATCH_ROOT}" \
                --threads "${threads}" \
                --minimum-r1-length "${MINIMUM_R1_LENGTH}" \
                --r2-rrna-mode "${R2_RRNA_MODE}" \
                --overlap-mode "${OVERLAP_MODE}" \
                --calibration-start "${CALIBRATION_START}" \
                --calibration-end "${CALIBRATION_END}" \
                --valid-r2-sample-modulus "${VALID_R2_MODULUS}" \
                --quality-sample-modulus "${QUALITY_MODULUS}" \
                --reconciliation-sample-modulus "${RECONCILIATION_MODULUS}" \
                --overlap-sample-modulus "${OVERLAP_MODULUS}" \
                --force
            ;;
        manifest-finalize)
            finalize_args=(
                --project "${PROJECT}"
                --output-dir "${AUDIT_ROOT}"
                --expected-kit "${EXPECTED_KIT}"
                --expected-sample-wells "${EXPECTED_SAMPLE_WELLS}"
                --expected-r2-mode "${R2_RRNA_MODE}"
            )
            if [[ "${FINALIZE_TITLE_MODE}" == "project" ]]; then
                finalize_args+=(--title "${PROJECT} full rRNA audit")
            fi
            python scripts/external_rrna_audit.py finalize "${finalize_args[@]}"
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
    printf '%s' \
        "CSM_PROJECT_DIR=${PROJECT_DIR},CSM_RESOURCE_CONFIG=${CSM_RESOURCE_CONFIG:-},CSM_RRNA_PROFILE=${PROFILE},CSM_RRNA_CONFIG=${CONFIG},CSM_RRNA_PROJECT=${PROJECT},CSM_RRNA_LIBRARY=${LIBRARY},CSM_RRNA_AUDIT_ROOT=${AUDIT_ROOT},CSM_RRNA_REFERENCE_DIR=${REFERENCE_DIR},CSM_RRNA_SCRATCH_ROOT=${SCRATCH_ROOT},CSM_RRNA_FASTQ_MANIFEST=${FASTQ_MANIFEST},CSM_RRNA_EXPECTED_R1_LENGTH=${EXPECTED_R1_LENGTH},CSM_RRNA_EXPECTED_R2_LENGTH=${EXPECTED_R2_LENGTH},CSM_RRNA_MINIMUM_R1_LENGTH=${MINIMUM_R1_LENGTH},CSM_RRNA_R2_MODE=${R2_RRNA_MODE},CSM_RRNA_OVERLAP_MODE=${OVERLAP_MODE},CSM_RRNA_VALID_R2_MODULUS=${VALID_R2_MODULUS},CSM_RRNA_QUALITY_MODULUS=${QUALITY_MODULUS},CSM_RRNA_RECONCILIATION_MODULUS=${RECONCILIATION_MODULUS},CSM_RRNA_OVERLAP_MODULUS=${OVERLAP_MODULUS},CSM_RRNA_CALIBRATION_START=${CALIBRATION_START},CSM_RRNA_CALIBRATION_END=${CALIBRATION_END},CSM_RRNA_EXPECTED_KIT=${EXPECTED_KIT},CSM_RRNA_EXPECTED_SAMPLE_WELLS=${EXPECTED_SAMPLE_WELLS},CSM_RRNA_FINALIZE_TITLE_MODE=${FINALIZE_TITLE_MODE},CSM_RRNA_LOG_DIR=${LOG_DIR}"
}

write_submission_manifest() {
    local destination="$1"
    local jobs_json="$2"
    python - "${destination}" "${PROFILE}" "${PROJECT}" "${LIBRARY}" \
        "${CONFIG}" "${FASTQ_MANIFEST}" "${jobs_json}" <<'PY'
import json
import sys
import time
from pathlib import Path

destination, profile, project, library, config, fastq_manifest, jobs_json = sys.argv[1:]
payload = {
    "schema_version": 1,
    "submitted_unix": time.time(),
    "profile": profile,
    "project": project,
    "library": library or None,
    "config": config,
    "fastq_manifest": fastq_manifest or None,
    "jobs": json.loads(jobs_json),
}
Path(destination).write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
PY
}

submit_pilot() {
    local n_libraries vars reference_spec reference_id full_spec full_id
    local aggregate_spec aggregate_id census_spec jobs
    [[ -f "${CONFIG}" ]]
    mkdir -p "${AUDIT_ROOT}" "${LOG_DIR}"
    n_libraries=$(library_count)
    [[ "${n_libraries}" -gt 0 ]]
    vars=$(common_qsub_vars)

    reference_spec=$(csm_qsub rrna_reference -terse -cwd -j y -o "${LOG_DIR}" \
        -N csm_rrna_ref \
        -v "${vars},CSM_RRNA_STAGE=reference" "${SCRIPT_PATH}")
    reference_id="${reference_spec%%.*}"
    full_spec=$(csm_qsub rrna_full -terse -cwd -j y -o "${LOG_DIR}" \
        -N csm_rrna_full \
        -t "1-${n_libraries}" -hold_jid "${reference_id}" \
        -v "${vars},CSM_RRNA_STAGE=pilot-full" "${SCRIPT_PATH}")
    full_id="${full_spec%%.*}"
    aggregate_spec=$(csm_qsub rrna_aggregate -terse -cwd -j y -o "${LOG_DIR}" \
        -N csm_rrna_aggregate \
        -hold_jid "${full_id}" \
        -v "${vars},CSM_RRNA_STAGE=pilot-aggregate" "${SCRIPT_PATH}")
    aggregate_id="${aggregate_spec%%.*}"
    census_spec=$(csm_qsub rrna_report -terse -cwd -j y -o "${LOG_DIR}" \
        -N csm_rrna_report \
        -hold_jid "${aggregate_id}" \
        -v "${vars},CSM_RRNA_STAGE=pilot-census" "${SCRIPT_PATH}")

    jobs=$(printf '{"reference":"%s","full_array":"%s","aggregate":"%s","census_report":"%s"}' \
        "${reference_spec}" "${full_spec}" "${aggregate_spec}" "${census_spec}")
    write_submission_manifest "${AUDIT_ROOT}/submission_manifest.json" "${jobs}"
    echo "reference=${reference_spec}"
    echo "full_array=${full_spec}"
    echo "aggregate=${aggregate_spec}"
    echo "census_report=${census_spec}"
}

submit_manifest() {
    local pair_count vars validate_spec validate_id preflight_spec preflight_id
    local preaggregate_spec preaggregate_id full_spec full_id final_spec jobs
    [[ -f "${CONFIG}" ]]
    [[ -f "${FASTQ_MANIFEST}" ]]
    [[ -n "${LIBRARY}" ]]
    [[ -f "${REFERENCE_DIR}/reference_manifest.json" ]]
    if [[ -f "${AUDIT_ROOT}/run_manifest.json" && "${CSM_RRNA_ALLOW_OVERWRITE:-false}" != "true" ]]; then
        echo "Refusing to replace completed output: ${AUDIT_ROOT}/run_manifest.json" >&2
        exit 2
    fi
    mkdir -p "${AUDIT_ROOT}/preflight" "${LOG_DIR}"
    pair_count=$(manifest_pair_count)
    [[ "${pair_count}" -gt 0 ]]
    vars=$(common_qsub_vars)

    validate_spec=$(csm_qsub rrna_external_validate -terse -cwd -j y -o "${LOG_DIR}" \
        -N rrna_ext_validate \
        -v "${vars},CSM_RRNA_STAGE=manifest-validate" "${SCRIPT_PATH}")
    validate_id="${validate_spec%%.*}"
    preflight_spec=$(csm_qsub rrna_external_preflight -terse -cwd -j y -o "${LOG_DIR}" \
        -N rrna_ext_preflight \
        -t "1-${pair_count}" -hold_jid "${validate_id}" \
        -v "${vars},CSM_RRNA_STAGE=manifest-preflight" "${SCRIPT_PATH}")
    preflight_id="${preflight_spec%%.*}"
    preaggregate_spec=$(csm_qsub rrna_external_preaggregate -terse -cwd -j y -o "${LOG_DIR}" \
        -N rrna_ext_preagg \
        -hold_jid "${preflight_id}" \
        -v "${vars},CSM_RRNA_STAGE=manifest-preaggregate" "${SCRIPT_PATH}")
    preaggregate_id="${preaggregate_spec%%.*}"
    full_spec=$(csm_qsub rrna_external_full -terse -cwd -j y -o "${LOG_DIR}" \
        -N rrna_ext_full \
        -hold_jid "${preaggregate_id}" \
        -v "${vars},CSM_RRNA_STAGE=manifest-full" "${SCRIPT_PATH}")
    full_id="${full_spec%%.*}"
    final_spec=$(csm_qsub rrna_external_finalize -terse -cwd -j y -o "${LOG_DIR}" \
        -N rrna_ext_final \
        -hold_jid "${full_id}" \
        -v "${vars},CSM_RRNA_STAGE=manifest-finalize" "${SCRIPT_PATH}")

    jobs=$(printf '{"validate":"%s","preflight_array":"%s","aggregate_preflight":"%s","full_audit":"%s","finalizer":"%s"}' \
        "${validate_spec}" "${preflight_spec}" "${preaggregate_spec}" \
        "${full_spec}" "${final_spec}")
    write_submission_manifest "${AUDIT_ROOT}/submission_manifest.json" "${jobs}"
    echo "validate=${validate_spec}"
    echo "preflight_array=${preflight_spec}"
    echo "aggregate_preflight=${preaggregate_spec}"
    echo "full_audit=${full_spec}"
    echo "finalize=${final_spec}"
}

submit_report_only() {
    local vars report_spec
    [[ "${PROFILE}" == "pilot" ]]
    mkdir -p "${LOG_DIR}"
    vars=$(common_qsub_vars)
    report_spec=$(csm_qsub rrna_report -terse -cwd -j y -o "${LOG_DIR}" \
        -N csm_rrna_report \
        -v "${vars},CSM_RRNA_STAGE=pilot-census" "${SCRIPT_PATH}")
    echo "census_report=${report_spec}"
}

if [[ -n "${STAGE}" ]]; then
    run_stage
else
    uger_init
    case "${ACTION}:${PROFILE}" in
        submit:pilot)
            submit_pilot
            ;;
        submit:manifest)
            submit_manifest
            ;;
        report:pilot)
            submit_report_only
            ;;
        *)
            echo "Usage: bash submit/submit_gex_rrna_audit.sh {submit|report} {pilot|manifest}" >&2
            exit 2
            ;;
    esac
fi
