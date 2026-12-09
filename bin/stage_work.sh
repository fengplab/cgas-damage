#!/usr/bin/env bash
# Rebuild a crossrun work/ sub-directory inside a Nextflow task from a staged upstream output, so the crossrun
# scripts find it where they expect it without ever writing into another task's directory.
#
#   stage_work.sh --copy SRC DST    copy SRC (following links) to DST: for small directories the step writes into
#   stage_work.sh --link SRC DST    DST is a new directory of symbolic links to SRC's entries (large, read-only
#                                   inputs such as the mappability track); files the crossrun helpers append to
#                                   (rename_log.tsv) are copied instead, so an append never reaches upstream
set -euo pipefail
[[ $# -eq 3 ]] || { echo "usage: stage_work.sh --copy|--link SRC DST" >&2; exit 2; }
mode="$1"; src="$2"; dst="$3"
[[ -d "$src" ]] || { echo "stage_work.sh: not a directory: $src" >&2; exit 1; }
[[ ! -e "$dst" ]] || { echo "stage_work.sh: $dst already exists" >&2; exit 1; }
mkdir -p "$(dirname "$dst")"
case "$mode" in
    --copy) cp -rL "$src" "$dst" ;;
    --link)
        mkdir -p "$dst"
        for f in "$src"/* "$src"/.[!.]*; do
            [[ -e "$f" ]] || continue
            n="$(basename "$f")"
            if [[ "$n" == rename_log.tsv ]]; then cp -L "$f" "$dst/$n"; else ln -s "$(readlink -f "$f")" "$dst/$n"; fi
        done ;;
    *) echo "stage_work.sh: mode must be --copy or --link" >&2; exit 2 ;;
esac
