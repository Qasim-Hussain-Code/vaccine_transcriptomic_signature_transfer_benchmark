#!/usr/bin/env bash
# helper functions for run_all.sh
# run_all.sh sources this file, on its own it does nothing

# shellcheck disable=SC2034
VTSB_LIB_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_DIR="$(cd "${VTSB_LIB_DIR}/.." && pwd)"
SCRIPTS_DIR="${REPO_DIR}/scripts"
LOG_DIR="${REPO_DIR}/logs"

################## find python ##################
# we try the --python option first, then python3, then python
# on Windows python3 can be a shortcut to the app store that does not run
# so we test each one and take the first that works
vtsb_python() {
    local want="${1:-}" p
    for p in "$want" python3 python; do
        [[ -z "$p" ]] && continue
        if "$p" -c "import sys; sys.exit(0 if sys.version_info >= (3, 10) else 1)" >/dev/null 2>&1; then
            echo "$p"
            return 0
        fi
    done
    echo "[error] no python 3.10 or newer found, please install one or pass --python" >&2
    return 3
}

################## finished stages ##################
# a finished stage leaves logs/<stage>.done and is skipped on the next run
# once one stage has run again, every stage after it runs again too
# the later stages read what the earlier ones wrote
vtsb_stamp() { echo "${LOG_DIR}/${1}.done"; }

VTSB_RAN_ONE=0

# usage: run_stage <number> <name> [options for the stage...]
run_stage() {
    local num="$1" stage="$2"
    shift 2
    # the stages before --from are left out
    # the 10# is there because bash reads 08 and 09 as octal numbers
    (( 10#$num >= 10#$FROM )) || return 0
    local stamp
    stamp="$(vtsb_stamp "$stage")"
    # with --force, or once an earlier stage has run again, we delete the old stamp
    if [[ "$FORCE" == "1" || "$VTSB_RAN_ONE" == "1" ]]; then
        rm -f "$stamp"
    fi
    if [[ -f "$stamp" ]]; then
        echo "[${stage}] already finished on $(cat "$stamp"), so we skip it (use --force to run it again)"
        return 0
    fi
    echo "[${stage}] started $(date -Iseconds)"
    # python runs with -u so that the progress lines show up while a stage is running
    if ! "$PY" -u "${SCRIPTS_DIR}/lib_measure.py" \
            --stage "$stage" \
            --out "${LOG_DIR}/${stage}.resources.tsv" \
            -- "$PY" -u "${SCRIPTS_DIR}/${stage}.py" "$@" 2>&1 | tee "${LOG_DIR}/${stage}.log"; then
        echo "[error] ${stage} stopped, the full output is in logs/${stage}.log" >&2
        exit 1
    fi
    # the stamp holds the time the stage finished
    date -Iseconds > "$stamp"
    VTSB_RAN_ONE=1
    vtsb_write_summary
}

# combine the tables of all finished stages into logs/summary.tsv
vtsb_write_summary() {
    local out="${LOG_DIR}/summary.tsv" f first=1
    : > "${out}.tmp"
    for f in "${LOG_DIR}"/[0-9][0-9]_*.resources.tsv; do
        [[ -f "$f" ]] || continue
        if (( first )); then
            head -1 "$f" >> "${out}.tmp"
            first=0
        fi
        tail -n +2 "$f" >> "${out}.tmp"
    done
    mv "${out}.tmp" "$out"
}
