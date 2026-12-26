#!/bin/bash
#$ -N build_gex_seed
#$ -q broad
#$ -hard
#$ -l os=RedHat7,h_vmem=4G,h_rt=0:10:00
#$ -binding linear:1
#$ -j y
set -euo pipefail
: "${PROJECT_ROOT:?Set PROJECT_ROOT}"
set +eu
source /broad/software/scripts/useuse
use .gcc-13.2.0
set -eu
command -v g++
out="${PROJECT_ROOT}/output/gex_invalid_guides_20261023/bin"
mkdir -p "${out}"
g++ -O3 -std=c++17 -static-libstdc++ -static-libgcc -pthread "${PROJECT_ROOT}/scripts/gex_guide_seed_scan.cpp" -lz -o "${out}/gex_guide_seed_scan"
ldd "${out}/gex_guide_seed_scan"
date -u +%FT%TZ > "${out}/_BUILD_SUCCESS"
