#!/usr/bin/env bash
# run the whole benchmark one stage after the other, from the downloads to the figures
# a finished stage is skipped on the next run
# so you can stop it at any point and start it again
# the time and peak memory of each stage go to logs/summary.tsv
# and the output of each stage goes to logs/<stage>.log
# once the data were downloaded, the stages took 79 minutes in all on our laptop with --jobs 4
# with one worker, the default, they took 3 hours 9 minutes
set -euo pipefail

usage() {
    cat <<'EOF'
usage:
  bash run_all.sh
  bash run_all.sh --jobs 4
  bash run_all.sh --from 04
  bash run_all.sh --data-dir /path/to/data --python /path/to/python

options:
  --from STAGE      stage number to start from, for example 04 (default: 00)
  --jobs N          worker processes for stages 04, 05, 06, 08 and 10 (default: 1)
                    each worker needs about 300 MB of memory, and the results do not change with N
  --data-dir PATH   folder for the downloads and the files in between (default: data/ in the repository)
  --python PATH     python to use (default: python3, or python when python3 does not run)
  --force           run the finished stages again
  -h, --help        show this text
EOF
}

################## helper functions ##################
REPO_DIR="$(cd "$(dirname "${BASH_SOURCE[0]:-$0}")" && pwd)"
# shellcheck source=scripts/lib_common.sh
source "${REPO_DIR}/scripts/lib_common.sh"

################## read the options ##################
FROM=00
FORCE=0
JOBS=1
PY_ARG=""
while [[ $# -gt 0 ]]; do
    case "$1" in
        --from)     FROM="$2";     shift 2 ;;
        --jobs)     JOBS="$2";     shift 2 ;;
        --data-dir) export VTSB_DATA_DIR="$2"; shift 2 ;;
        --python)   PY_ARG="$2";   shift 2 ;;
        --force)    FORCE=1;       shift ;;
        -h|--help)  usage; exit 0 ;;
        *) echo "[error] unknown option: $1" >&2; usage >&2; exit 1 ;;
    esac
done
if [[ ! "$FROM" =~ ^[0-9]{2}$ ]]; then
    echo "[error] --from takes a two digit stage number, for example 04" >&2
    exit 1
fi
if [[ ! "$JOBS" =~ ^[1-9][0-9]*$ ]]; then
    echo "[error] --jobs takes a whole number of 1 or more" >&2
    exit 1
fi

################## settings ##################
PY="$(vtsb_python "$PY_ARG")"
mkdir -p "$LOG_DIR"
# one thread for the numeric libraries, so the numbers do not change from one run to the next
# the stages are small, so this costs little time
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
# and a fixed hash seed for python
export PYTHONHASHSEED=0
echo "[run_all] using $("$PY" --version 2>&1) from ${PY}"

################## check the environment ##################
run_stage 00 00_check_environment

################## download the data ##################
# 17 files, 182 MB in all, from GEO, NCBI, GitHub, MSigDB and the publisher of the BNT162b2 paper
# NCBI was slow on our connection, and single files took up to 15 minutes (logs/01_download_data.first_run.tsv)
# if a download stops, please run this again, the files that are already there are kept
run_stage 01 01_download_data

################## cohorts, genes and labels ##################
run_stage 02 02_prepare_cohorts

################## features ##################
run_stage 03 03_build_features

################## transfer, permutation null and clinical comparison ##################
# stages 04, 08 and 10 take most of the time
# this one took 20 minutes on our laptop with --jobs 4
# most of that is the nested cross validation of the gene level models
run_stage 04 04_transfer_benchmark --jobs "$JOBS"

################## random gene modules ##################
# 100 draws, about 1 minute with --jobs 4
run_stage 05 05_random_module_null --jobs "$JOBS"

################## leakage audit ##################
# 7 minutes with --jobs 4
# the elastic net on the pooled genes takes most of it
run_stage 06 06_leakage_audit --jobs "$JOBS"

################## module conservation ##################
run_stage 07 07_module_conservation

################## labels corrected for the baseline titer ##################
# 19 minutes with --jobs 4
# again most of it is the nested cross validation of the gene level models
run_stage 08 08_label_sensitivity --jobs "$JOBS"

################## detectable effects and pooled targets ##################
# about 1 minute
# most of it goes into the simulated cohorts of each target size
run_stage 09 09_power_and_pooling

################## each influenza cohort with enough people as the source ##################
# 31 minutes with --jobs 4
# most of it is the nested cross validation of the eight gene level source models
run_stage 10 10_source_swap --jobs "$JOBS"

################## figures ##################
run_stage 11 11_figures

################## time and memory of every stage ##################
echo
echo "[run_all] finished, time and memory per stage:"
column -t -s $'\t' "${LOG_DIR}/summary.tsv"
