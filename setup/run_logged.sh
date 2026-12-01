#!/usr/bin/env bash
# Run one command as a logged setup step: logs/<step>_<YYYYmmdd-HHMMSS>.log with the command, the version of
# the program it runs, and everything it printed.
#   bash setup/run_logged.sh <step name> <command> [args ...]
set -euo pipefail
[[ $# -ge 2 ]] || { echo "usage: run_logged.sh <step name> <command> [args ...]" >&2; exit 2; }
source "$(dirname "${BASH_SOURCE[0]}")/lib_setup.sh"
step="$1"; shift
start_log "$step" "$@"
log_versions "$1"
if [[ "$1" == "Rscript" ]]; then
    echo "-- R packages"
    Rscript -e 'for (p in c("AnnotationHub", "rtracklayer")) if (requireNamespace(p, quietly = TRUE)) cat(sprintf("%-22s %s\n", p, as.character(packageVersion(p))))'
fi
"$@"
