#!/usr/bin/env bash
# Shared logging for the one-off setup steps. Source it, then call start_log first thing:
#
#   source "$(dirname "${BASH_SOURCE[0]}")/lib_setup.sh"
#   start_log <step name> "$@"
#   log_versions liftOver bedtools          # one line per tool, from the tool itself
#   ...
#   log_outputs <file> [<file> ...]         # path, size and sha256 of every output
#
# Every run writes ONE log, stdout and stderr combined, to <project dir>/logs/<step>_<YYYYmmdd-HHMMSS>.log.
# The project dir is $CGAS_PROJECT_DIR if set, else the directory the command was started from, which must be
# the repository clone on BeeGFS (the same directory Nextflow is launched from). Under Slurm that is
# $SLURM_SUBMIT_DIR.
set -euo pipefail
export LC_ALL=C

_setup_project_dir() {
    local d="${CGAS_PROJECT_DIR:-${SLURM_SUBMIT_DIR:-$PWD}}"
    ( cd "$d" && pwd )
}

start_log() {
    local step="$1"; shift
    PROJECT_DIR="$(_setup_project_dir)"
    case "$PROJECT_DIR" in
        /home/bradlem9/isilon/*)
            echo "ERROR: run the setup steps from the project directory on BeeGFS, not from NFS ($PROJECT_DIR)" >&2
            exit 1 ;;
    esac
    mkdir -p "$PROJECT_DIR/logs"
    SETUP_LOG="$PROJECT_DIR/logs/${step}_$(date +%Y%m%d-%H%M%S).log"
    export PROJECT_DIR SETUP_LOG
    exec > >(tee -a "$SETUP_LOG") 2>&1
    echo "== $step"
    echo "started   $(date -u +%Y-%m-%dT%H:%M:%SZ) on $(hostname)${SLURM_JOB_ID:+ (Slurm job $SLURM_JOB_ID)}"
    echo "project   $PROJECT_DIR"
    echo "command   ${BASH_SOURCE[1]:-$0}"
    local a i=0
    for a in "$@"; do i=$((i + 1)); printf 'arg %-5s %s\n' "$i" "$a"; done
    echo "log       $SETUP_LOG"
    trap '_setup_finish $?' EXIT
}

_setup_finish() {
    echo "finished  $(date -u +%Y-%m-%dT%H:%M:%SZ) exit status $1"
}

# One line per tool. Each tool reports its version differently, so the command is chosen per tool; a tool
# that is not on PATH is an error, because the step needs it.
log_versions() {
    local t v
    echo "-- tool versions"
    for t in "$@"; do
        command -v "$t" > /dev/null || { echo "ERROR: $t not found on PATH (run through 'pixi run -e setup ...')" >&2; exit 1; }
        case "$t" in
            liftOver|bigWigAverageOverBed|bigWigToBedGraph|bedGraphToBigWig)
                # UCSC tools print usage (with no version flag) and exit non-zero; the bioconda build is the version
                v="$(conda_version "ucsc-$(printf '%s' "$t" | tr '[:upper:]' '[:lower:]')")" ;;
            python|python3) v="$("$t" --version 2>&1)" ;;
            Rscript)        v="$(Rscript --version 2>&1 | head -n 1)" ;;
            curl)           v="$(curl --version | head -n 1)" ;;
            samtools)       v="$(samtools --version | head -n 1)" ;;
            *)              v="$("$t" --version 2>&1 | head -n 1)" ;;
        esac
        printf '%-22s %s\n' "$t" "$v"
    done
}

# Version of a conda package in the active pixi environment, from its conda-meta record.
conda_version() {
    local p="$1" f
    [[ -n "${CONDA_PREFIX:-}" ]] || { echo "unknown (CONDA_PREFIX not set; run through pixi)"; return 0; }
    for f in "$CONDA_PREFIX"/conda-meta/"$p"-[0-9]*.json; do
        [[ -e "$f" ]] || continue
        basename "$f" .json | sed "s/^$p-//"
        return 0
    done
    echo "unknown ($p not in $CONDA_PREFIX/conda-meta)"
}

log_outputs() {
    local f
    echo "-- outputs"
    for f in "$@"; do
        [[ -e "$f" ]] || { echo "ERROR: expected output missing: $f" >&2; exit 1; }
        if [[ -d "$f" ]]; then
            printf '%s/ (directory, %s files)\n' "$f" "$(find "$f" -type f | wc -l | tr -d ' ')"
        else
            printf '%s\t%s bytes\tsha256 %s\n' "$f" "$(wc -c < "$f" | tr -d ' ')" "$(sha256sum "$f" | cut -d' ' -f1)"
        fi
    done
}

# Write into <dir>.tmp.<pid>, move into place only when the step finished. Usage:
#   OUT_FINAL=/path/out; OUT="$(stage_dir "$OUT_FINAL")"; ...; publish_dir "$OUT" "$OUT_FINAL"
stage_dir() {
    local final="$1" tmp
    tmp="${final%/}.tmp.$$"
    rm -rf -- "$tmp"; mkdir -p -- "$tmp"
    ( cd "$tmp" && pwd )
}
publish_dir() {
    local tmp="$1" final="$2"
    if [[ -e "$final" ]]; then
        local old; old="${final%/}.previous.$(date +%Y%m%d-%H%M%S)"
        mv -- "$final" "$old"
        echo "previous output kept as $old"
    fi
    mv -- "$tmp" "$final"
}
