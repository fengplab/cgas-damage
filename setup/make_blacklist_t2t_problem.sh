#!/usr/bin/env bash
# Blacklist 2 of 2: T2T regions that are problematic in their own right, whatever data you put on them.
#
# One-off setup step; its output is a pipeline input (params.external_blacklists).
# Log: <project dir>/logs/blacklist_t2t_problem_<YYYYmmdd-HHMMSS>.log
#
#   pixi run -e setup blacklist-t2t --sizes <T2T chrom.sizes> --outdir DIR \
#        --add excluderanges=T2T.excluderanges.bed \
#        --add gaps=T2T.UCSC.gap.bed \
#        --add rdna=/home/bradlem9/isilon/.../rdnaModel.bed
#
#   --sizes FILE   T2T chrom.sizes in the same contig naming as the rest of your run
#                  (the pipeline's annot/genome.sizes, or crossrun's work/annot/genome.sizes)
#   --outdir DIR
#   --add NAME=FILE  repeatable. A BED in T2T coordinates. NAME appears in the summary so you can see
#                  what each source contributed, and in column 4 of the per-source output.
#   --allow-missing  skip an --add whose file does not exist, instead of failing (off by default:
#                  a silently missing exclusion set is worse than a stopped run)
#
# Export the excluderanges sets with setup/export_t2t_exclusions.R (pixi run -e setup export-exclusions <dir>). Do NOT add T2T.UCSC.censat here: it is
# available in the same package and it would remove the satellite compartment, which is the thing this
# project studies.
#
# Output in --outdir
#   blacklist_t2t_problematic.bed  the union, merged: THIS IS THE FILE
#   t2t_problem_sources.bed        the same intervals before merging, with the source name in column 4
#   t2t_problem_summary.tsv        per source: intervals, bp, and bp that no earlier source already had
#
# Coordinates: BED in, BED out, 0-based half-open throughout. No conversion is applied.
set -euo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/lib_setup.sh"
ARGS=("$@")

SIZES=""; OUT=""; ALLOW_MISSING=0; ADDS=()
while (( $# )); do
    case "$1" in
        --sizes) SIZES="${2:?}"; shift 2 ;;
        --outdir) OUT="${2:?}"; shift 2 ;;
        --add) ADDS+=("${2:?}"); shift 2 ;;
        --allow-missing) ALLOW_MISSING=1; shift ;;
        -h|--help) sed -n '2,28p' "${BASH_SOURCE[0]}"; exit 0 ;;
        *) echo "ERROR: unknown option $1" >&2; exit 2 ;;
    esac
done
for v in SIZES OUT; do
    [[ -n "${!v}" ]] || { echo "ERROR: --${v,,} is required (try --help)" >&2; exit 2; }
    [[ "${!v}" != -* ]] || { echo "ERROR: --${v,,} got '${!v}', which is an option, not a path." >&2; exit 2; }
done
(( ${#ADDS[@]} )) || { echo "ERROR: at least one --add NAME=FILE is required" >&2; exit 2; }
command -v bedtools >/dev/null || { echo "ERROR: bedtools not found on PATH" >&2; exit 1; }
[[ -s "$SIZES" ]] || { echo "ERROR: sizes not found or empty: $SIZES" >&2; exit 1; }
start_log blacklist_t2t_problem "${ARGS[@]}"
log_versions bedtools
OUT_FINAL="$OUT"; OUT="$(stage_dir "$OUT_FINAL")"
log() { printf '[%s] %s\n' "$(date +%H:%M:%S)" "$*" >&2; }

sort -k1,1 "$SIZES" > "$OUT/t2t.sizes.sorted"
GENOME_BP=$(awk '{s += $2} END{print s + 0}' "$OUT/t2t.sizes.sorted")
log "T2T: $(wc -l < "$OUT/t2t.sizes.sorted" | tr -d ' ') contigs, $GENOME_BP bp"

: > "$OUT/sources.bed"
: > "$OUT/summary.rows"
RUNNING="$OUT/running.bed"; : > "$RUNNING"
N_SRC=0
for spec in "${ADDS[@]}"; do
    case "$spec" in *=*) ;; *) echo "ERROR: --add takes NAME=FILE, got '$spec'" >&2; exit 2 ;; esac
    name="${spec%%=*}"; file="${spec#*=}"
    [[ -n "$name" && "$name" != *[^A-Za-z0-9_-]* ]] || { echo "ERROR: --add name '$name' must be letters, digits, _ or -" >&2; exit 2; }
    if [[ ! -s "$file" ]]; then
        if (( ALLOW_MISSING )); then log "WARNING: $name: not found or empty, skipped: $file"; continue; fi
        echo "ERROR: --add $name: file not found or empty: $file" >&2; exit 1
    fi
    # normalise to BED3, drop headers, clip to the contigs this run has
    awk -F'\t' -v n="$name" 'BEGIN{OFS="\t"}
        /^(#|track|browser)/ { next }
        NF < 3 { print "ERROR: " FILENAME " line " NR ": fewer than 3 BED columns" > "/dev/stderr"; exit 1 }
        { print $1, $2, $3, n }' "$file" > "$OUT/$name.raw.bed"
    RAW_N=$(wc -l < "$OUT/$name.raw.bed")
    awk -F'\t' 'BEGIN{OFS="\t"} NR==FNR { L[$1] = $2; next }
                ($1 in L) { s = $2 + 0; e = $3 + 0; if (e > L[$1]) e = L[$1]; if (s < 0) s = 0; if (s < e) print $1, s, e, $4 }' \
        "$OUT/t2t.sizes.sorted" "$OUT/$name.raw.bed" | sort -k1,1 -k2,2n > "$OUT/$name.bed"
    KEEP_N=$(wc -l < "$OUT/$name.bed")
    if (( KEEP_N == 0 )); then
        echo "ERROR: $name: none of its $RAW_N intervals are on contigs named in $SIZES." >&2
        echo "       Its contig names look like: $(cut -f1 "$OUT/$name.raw.bed" | sort -u | head -3 | tr '\n' ' ')" >&2
        echo "       The run's names look like:  $(cut -f1 "$OUT/t2t.sizes.sorted" | head -3 | tr '\n' ' ')" >&2
        exit 1
    fi
    (( RAW_N == KEEP_N )) || log "WARNING: $name: $(( RAW_N - KEEP_N )) interval(s) off-contig or past a contig end were dropped"
    BP=$(cut -f1-3 "$OUT/$name.bed" | bedtools merge -i - | awk '{s += $3 - $2} END{print s + 0}')
    # how much this source adds that nothing before it already covered
    if [[ -s "$RUNNING" ]]; then
        NEW_BP=$(cut -f1-3 "$OUT/$name.bed" | bedtools merge -i - \
                 | bedtools subtract -a - -b "$RUNNING" | awk '{s += $3 - $2} END{print s + 0}')
    else
        NEW_BP=$BP
    fi
    cat "$OUT/$name.bed" >> "$OUT/sources.bed"
    cut -f1-3 "$OUT/sources.bed" | sort -k1,1 -k2,2n | bedtools merge -i - > "$RUNNING.next"
    mv "$RUNNING.next" "$RUNNING"
    printf '%s\t%s\t%s\t%s\t%s\n' "$name" "$KEEP_N" "$BP" "$NEW_BP" "$file" >> "$OUT/summary.rows"
    log "$name: $KEEP_N intervals, $BP bp ($NEW_BP bp not already covered)"
    rm -f "$OUT/$name.raw.bed" "$OUT/$name.bed"
    N_SRC=$(( N_SRC + 1 ))
done
(( N_SRC > 0 )) || { echo "ERROR: every --add was skipped; nothing to build" >&2; exit 1; }

sort -k1,1 -k2,2n "$OUT/sources.bed" > "$OUT/t2t_problem_sources.bed"
cut -f1-3 "$OUT/t2t_problem_sources.bed" | bedtools merge -i - > "$OUT/blacklist_t2t_problematic.bed"
BL_N=$(wc -l < "$OUT/blacklist_t2t_problematic.bed")
BL_BP=$(awk '{s += $3 - $2} END{print s + 0}' "$OUT/blacklist_t2t_problematic.bed")
KEPT_BP=$(( GENOME_BP - BL_BP ))
(( BL_BP > 0 )) || { echo "ERROR: the merged blacklist is empty" >&2; exit 1; }
(( KEPT_BP > 0 )) || { echo "ERROR: no T2T sequence survives the blacklist" >&2; exit 1; }

{ printf 'source\tintervals\tbp\tbp_not_already_covered\tfile\n'
  cat "$OUT/summary.rows"
  printf 'MERGED\t%s\t%s\t%s\t%s\n' "$BL_N" "$BL_BP" "$BL_BP" "$OUT_FINAL/blacklist_t2t_problematic.bed"
  printf '#t2t_total_bp\t%s\n' "$GENOME_BP"
  printf '#usable_bp\t%s\n' "$KEPT_BP"
  printf '#usable_fraction\t%s\n' "$(awk -v a="$KEPT_BP" -v b="$GENOME_BP" 'BEGIN{printf "%.4f", (b ? a / b : 0)}')"
} > "$OUT/t2t_problem_summary.tsv"

rm -f "$OUT/sources.bed" "$OUT/summary.rows" "$RUNNING" "$OUT/t2t.sizes.sorted"
log "usable: $KEPT_BP bp of $GENOME_BP ($(awk -v a="$KEPT_BP" -v b="$GENOME_BP" 'BEGIN{printf "%.1f%%", 100*a/b}'))"
publish_dir "$OUT" "$OUT_FINAL"
OUT="$OUT_FINAL"
log_outputs "$OUT/blacklist_t2t_problematic.bed" "$OUT/t2t_problem_sources.bed" "$OUT/t2t_problem_summary.tsv"
