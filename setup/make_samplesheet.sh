#!/usr/bin/env bash
# Build the pipeline's sample sheet: one row per IP, with explicit BAM, input BAM and peak paths.
#
#   pixi run -e setup samplesheet --config conf/config_damage.yaml --out samplesheet_damage.tsv \
#       [--sheet sample_metadata.xlsx --results-root <nf-core results root> [--run-id damage01]]
#
# One-off setup step: cluster, login node, from the project directory on BeeGFS (it reads the nf-core results on
# NFS but copies nothing). With --sheet, the crossrun manifest is first rebuilt from the project sample sheet
# (setup/make_manifest.py; written next to --out as <out>.manifest.tsv); without it, the config's manifest is
# used. Then every sample's files are resolved and checked (setup/resolve_samplesheet.py).
# Log: <project dir>/logs/samplesheet_<YYYYmmdd-HHMMSS>.log
set -euo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/lib_setup.sh"
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ARGS=("$@")
CONFIG=""; OUT=""; SHEET=""; ROOT=""; RUN_ID="damage01"
while (( $# )); do
    case "$1" in
        --config) CONFIG="${2:?}"; shift 2 ;;
        --out) OUT="${2:?}"; shift 2 ;;
        --sheet) SHEET="${2:?}"; shift 2 ;;
        --results-root) ROOT="${2:?}"; shift 2 ;;
        --run-id) RUN_ID="${2:?}"; shift 2 ;;
        -h|--help) sed -n '2,12p' "${BASH_SOURCE[0]}"; exit 0 ;;
        *) echo "ERROR: unknown option $1" >&2; exit 2 ;;
    esac
done
[[ -n "$CONFIG" && -n "$OUT" ]] || { echo "ERROR: --config and --out are required" >&2; exit 2; }
[[ -z "$SHEET" || -n "$ROOT" ]] || { echo "ERROR: --sheet needs --results-root" >&2; exit 2; }
start_log samplesheet "${ARGS[@]}"
log_versions python3
echo "pyyaml                 $(python3 -c 'import yaml; print(yaml.__version__)')"
MANIFEST=()
if [[ -n "$SHEET" ]]; then
    echo "openpyxl               $(python3 -c 'import openpyxl; print(openpyxl.__version__)')"
    python3 "$HERE/make_manifest.py" --sheet "$SHEET" --results-root "$ROOT" --run-id "$RUN_ID" --out "$OUT.manifest.tsv"
    MANIFEST=(--manifest "$OUT.manifest.tsv")
fi
python3 "$HERE/resolve_samplesheet.py" --config "$CONFIG" "${MANIFEST[@]}" --out "$OUT"
if [[ -n "$SHEET" ]]; then log_outputs "$OUT.manifest.tsv" "$OUT"; else log_outputs "$OUT"; fi
