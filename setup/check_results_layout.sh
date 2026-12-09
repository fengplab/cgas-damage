#!/usr/bin/env bash
# Why make_manifest.py cannot find a sample's nf-core output: compare the sample IDs the sheet expects
# against the directories that actually exist. Diagnostic only (prints to the terminal; writes nothing).
#
#   python3 setup/make_manifest.py --sheet sample_metadata.xlsx --allow-missing-results \
#       --results-dir '<root>/{sample_id}' --out /tmp/m.tsv
#   cut -f1 /tmp/m.tsv | tail -n +2 > expected_ids.txt
#   bash setup/check_results_layout.sh <root> expected_ids.txt
#
# Reading the output:
#   DIR yes, MACS3 a path   this sample is ready
#   DIR NO                  no directory of that name -- not run yet, or named differently on disk
#   DIR yes, MACS3 NO       the run exists but peak calling did not finish
#   the trailing list       directories on disk that no expected sample_id matches: if your missing
#                           samples appear here under other names, the sheet and the runs disagree
set -euo pipefail
ROOT="${1:?results root}"; IDS="${2:?file of expected sample_ids}"
printf '%-46s %-6s %s\n' SAMPLE DIR MACS3_PEAK_DIR
while read -r s; do
    [ -n "$s" ] || continue
    d="$ROOT/$s"; dir=NO; mac=NO
    if [ -d "$d" ]; then
        dir=yes
        found=$(find "$d" -maxdepth 4 -path '*/merged_library/macs3/*_peak' -type d -print -quit)
        if [ -n "$found" ]; then mac=$found; fi
    fi
    printf '%-46s %-6s %s\n' "$s" "$dir" "$mac"
done < "$IDS"
echo "--- directories under $ROOT that no expected sample_id claims:"
T="$(mktemp -d)"
find "$ROOT" -maxdepth 1 -mindepth 1 -type d -printf '%f\n' | sort -u > "$T/on_disk.txt"
sort -u "$IDS" > "$T/wanted.txt"
comm -13 "$T/wanted.txt" "$T/on_disk.txt" | sed 's/^/  /'
rm -rf "$T"
