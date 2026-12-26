#!/bin/bash
#$ -N invalid_gex
#$ -q broad
#$ -hard
#$ -l os=RedHat8,h_vmem=4G,h_rt=4:00:00
#$ -pe smp 2
#$ -binding linear:2
#$ -t 1-4
#$ -tc 4
#$ -j y
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
: "${PROJECT_ROOT:?Set PROJECT_ROOT}"
: "${RUN_DIR:?Set RUN_DIR}"
: "${MAX_READS:=0}"
: "${SGE_TASK_ID:?Run as an array}"
libraries=(C1 C2 T1 T2);library="${libraries[$((SGE_TASK_ID-1))]}"
trap 'status=$?;if ((status != 0));then echo "exit=$status" > "${RUN_DIR}/_FAILED.${SGE_TASK_ID}";fi' EXIT
# gex_guide_seed_scan runs exactly two threads (R1 Aho-Corasick scan plus the
# synchronized R2 decoder); '-pe smp 2' reserves them. Refuse a smaller grant.
seed_scan_threads=2
slots="${NSLOTS:?UGER did not provide NSLOTS}"
if ((slots < seed_scan_threads)); then
  echo "ERROR: gex_guide_seed_scan needs ${seed_scan_threads} slots, NSLOTS=${slots} (-pe smp in submit/submit_gex_invalid_guides.sh)" >&2; exit 2
fi
# Environment: environment.conda_prefix/conda_env of config.yaml, no personal fallback.
config_value() {
  sed -n "s/^ *$1: *\"\{0,1\}\([^\"#]*\)\"\{0,1\}.*/\1/p" "${PROJECT_ROOT}/config.yaml" | head -1 | sed 's/ *$//; s:/*$::'
}
conda_prefix="$(config_value conda_prefix)";conda_env="$(config_value conda_env)"
[[ -n "${conda_prefix}" && -n "${conda_env}" && -x "${conda_prefix}/condabin/conda" ]] || {
  echo "ERROR: environment.conda_prefix/conda_env in ${PROJECT_ROOT}/config.yaml do not name a conda installation and environment" >&2; exit 2; }
eval "$("${conda_prefix}/condabin/conda" shell.bash hook)";conda activate "${conda_env}"
cd "${PROJECT_ROOT}"
out="${RUN_DIR}/${library}";mkdir -p "${out}"
python -B scripts/qc_gex_invalid_guides.py --mode prepare --config config.yaml --output "${RUN_DIR}" --library "${library}" > "${out}/fastq_paths.txt"
mapfile -t fastq_paths < "${out}/fastq_paths.txt"
binary="${SEED_SCANNER:-${PROJECT_ROOT}/output/gex_invalid_guides_20261023/bin/gex_guide_seed_scan}"
[[ -x "${binary}" ]] || { echo "Build the shared seed scanner first" >&2; exit 2; }
"${binary}" "${fastq_paths[0]}" "${fastq_paths[1]}" "${out}/seed_candidates.tsv.gz" "${out}/raw_seed_summary.json" "${out}/seeds.txt" "${MAX_READS}"
python -B scripts/qc_gex_invalid_guides.py --mode finalize --config config.yaml --output "${RUN_DIR}" --library "${library}"
