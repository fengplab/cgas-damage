#!/usr/bin/env bash
# Blacklist 1 of 2: T2T regions the external data's assembly (hg19, or hg38) cannot speak to.
#
#   sbatch setup/make_blacklist_reach.sbatch --chain <hs1.hg19.rbest.chain.gz> --sizes <T2T chrom.sizes> --outdir DIR [options]
#   (or directly: pixi run -e setup blacklist-reach ...)
#
# One-off setup step. Its output is a pipeline input (params.external_blacklists).
# Log: <project dir>/logs/blacklist_reach_<YYYYmmdd-HHMMSS>.log
#
# Required
#   --chain FILE     the hs1-REFERENCED reciprocal-best chain, hs1.hg19.rbest.chain.gz, from
#                    https://hgdownload2.soe.ucsc.edu/goldenPath/hs1/vsHg19/reciprocalBest
#                    Reciprocal best means each region's best alignment one way is also the best back,
#                    so the mapping is 1:1 by construction: no tile lands in two places, and no two hg19
#                    regions collapse onto one T2T region. The script checks the orientation itself and
#                    tells you to swap files if you hand it the hg19-referenced one.
#   --sizes FILE     T2T chrom.sizes, in the SAME contig naming as the rest of your run
#                    (the pipeline's annot/genome.sizes, or crossrun's work/annot/genome.sizes)
#   --build NAME     the external data's assembly, used in the output file name (default hg19)
#   --outdir DIR
#
# Optional layers, each off by default because each one is a judgement call
#   --min-block N    ignore aligned blocks shorter than N bp (default 0 = keep all). A 30 bp island of
#                    alignment inside unalignable sequence is not somewhere you can carry a signal.
#   --hg19-exclude FILE   BED, in hg19 coordinates, of regions that are artefacts in hg19 itself
#                    (excluderanges hg19.Boyle.hg19-Excludable.v2, AH107314). Lifted forward and added,
#                    so hg19 pile-up artefacts do not arrive on T2T looking like real signal.
#   --fwd-chain FILE the hg19-REFERENCED chain hg19.hs1.rbest.chain.gz; required by --hg19-exclude
#   --unreportable FILE   BED, already in T2T coordinates, of places the assay cannot report on at its
#                    own read length (see README: the undamaged and naked-DNA tracks are the empirical
#                    version of this). Added as given.
#
# Output in --outdir
#   reachable_t2t.bed              T2T sequence with a 1:1 hg19 counterpart, merged
#   blacklist_<build>_unreachable.bed   everything else: THIS IS THE FILE
#   <build>_reach_summary.tsv         bp at every layer, so you can see what each one cost
#
# Coordinates: chain target blocks are 0-based half-open on the + strand, which is BED already; no
# conversion is applied anywhere in this script. BED in, BED out.
set -euo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/lib_setup.sh"
ARGS=("$@")

CHAIN=""; SIZES=""; OUT=""; MINBLOCK=0; HG19EX=""; FWDCHAIN=""; UNREP=""; BUILD=hg19
while (( $# )); do
    case "$1" in
        --chain) CHAIN="${2:?}"; shift 2 ;;
        --sizes) SIZES="${2:?}"; shift 2 ;;
        --outdir) OUT="${2:?}"; shift 2 ;;
        --build) BUILD="${2:?}"; shift 2 ;;
        --min-block) MINBLOCK="${2:?}"; shift 2 ;;
        --hg19-exclude) HG19EX="${2:?}"; shift 2 ;;
        --fwd-chain) FWDCHAIN="${2:?}"; shift 2 ;;
        --unreportable) UNREP="${2:?}"; shift 2 ;;
        -h|--help) sed -n '2,40p' "${BASH_SOURCE[0]}"; exit 0 ;;
        *) echo "ERROR: unknown option $1" >&2; exit 2 ;;
    esac
done
for v in CHAIN SIZES OUT; do
    [[ -n "${!v}" ]] || { echo "ERROR: --${v,,} is required (try --help)" >&2; exit 2; }
    [[ "${!v}" != -* ]] || { echo "ERROR: --${v,,} got '${!v}', which is an option, not a path." >&2; exit 2; }
done
command -v bedtools >/dev/null || { echo "ERROR: bedtools not found on PATH" >&2; exit 1; }
[[ -s "$CHAIN" ]] || { echo "ERROR: chain not found or empty: $CHAIN" >&2; exit 1; }
[[ -s "$SIZES" ]] || { echo "ERROR: sizes not found or empty: $SIZES" >&2; exit 1; }
[[ -n "$HG19EX" && -z "$FWDCHAIN" ]] && { echo "ERROR: --hg19-exclude needs --fwd-chain (hg19.hs1.rbest.chain.gz)" >&2; exit 2; }
case "$BUILD" in *[!A-Za-z0-9._-]*|"") echo "ERROR: --build must be a plain name like hg19" >&2; exit 2 ;; esac
start_log blacklist_reach "${ARGS[@]}"
log_versions bedtools
[[ -z "$HG19EX" ]] || log_versions liftOver
OUT_FINAL="$OUT"; OUT="$(stage_dir "$OUT_FINAL")"
BLF="blacklist_${BUILD}_unreachable.bed"
log() { printf '[%s] %s\n' "$(date +%H:%M:%S)" "$*" >&2; }
cat_maybe_gz() { case "$1" in *.gz) gzip -dc -- "$1" ;; *) cat -- "$1" ;; esac; }

sort -k1,1 "$SIZES" > "$OUT/t2t.sizes.sorted"
GENOME_BP=$(awk '{s += $2} END{print s + 0}' "$OUT/t2t.sizes.sorted")
log "T2T: $(wc -l < "$OUT/t2t.sizes.sorted" | tr -d ' ') contigs, $GENOME_BP bp"

# ---------------------------------------------------------------- chain -> target-side blocks
# A chain header is: chain score tName tSize tStrand tStart tEnd qName qSize qStrand qStart qEnd id
# then block lines "size dt dq", the last one just "size". Target coords are always + strand.
chain_target_bed() {
    cat_maybe_gz "$1" | awk -v minb="$2" 'BEGIN{OFS="\t"}
        $1 == "chain" { t = $3; pos = $6; next }
        NF == 3 { if ($1 >= minb) print t, pos, pos + $1; pos += $1 + $2; next }
        NF == 1 { if ($1 >= minb) print t, pos, pos + $1; pos += $1; next }'
}

# Which assembly is this chain referenced to? Guessing would silently produce a blacklist of the whole
# genome, so check the target names against the sizes file instead.
cat_maybe_gz "$CHAIN" | awk '$1 == "chain" {print $3}' | sort -u > "$OUT/chain.tnames"
cut -f1 "$OUT/t2t.sizes.sorted" | sort -u > "$OUT/sizes.names"
SHARED=$(comm -12 "$OUT/chain.tnames" "$OUT/sizes.names" | wc -l | tr -d ' ')
N_TNAME=$(wc -l < "$OUT/chain.tnames" | tr -d ' ')
if (( SHARED == 0 )); then
    echo "ERROR: none of the chain's $N_TNAME target contig names appear in $SIZES." >&2
    echo "       --chain must be the hs1-REFERENCED chain (hs1.hg19.rbest.chain.gz), whose target is T2T." >&2
    echo "       If you passed hg19.hs1.rbest.chain.gz, swap the two files." >&2
    echo "       chain targets look like: $(head -3 "$OUT/chain.tnames" | tr '\n' ' ')" >&2
    echo "       sizes contigs look like: $(head -3 "$OUT/sizes.names" | tr '\n' ' ')" >&2
    exit 1
fi
log "chain targets: $SHARED of $N_TNAME contig names match $SIZES"

chain_target_bed "$CHAIN" "$MINBLOCK" | sort -k1,1 -k2,2n > "$OUT/reach.raw.bed"
N_BLOCK=$(wc -l < "$OUT/reach.raw.bed")
(( N_BLOCK > 0 )) || { echo "ERROR: no aligned blocks parsed from $CHAIN" >&2; exit 1; }
# keep only contigs the run actually has, and clip anything overhanging a contig end
awk -F'\t' 'BEGIN{OFS="\t"} NR==FNR { L[$1] = $2; next }
            ($1 in L) { s = $2; e = $3; if (e > L[$1]) e = L[$1]; if (s < e) print $1, s, e }' \
    "$OUT/t2t.sizes.sorted" "$OUT/reach.raw.bed" | sort -k1,1 -k2,2n > "$OUT/reach.clipped.bed"
DROPPED=$(( N_BLOCK - $(wc -l < "$OUT/reach.clipped.bed") ))
(( DROPPED == 0 )) || log "WARNING: $DROPPED block(s) on contigs absent from $SIZES, or past a contig end, were dropped"
bedtools merge -i "$OUT/reach.clipped.bed" > "$OUT/reachable_t2t.bed"
REACH_BP=$(awk '{s += $3 - $2} END{print s + 0}' "$OUT/reachable_t2t.bed")
log "reciprocal-best alignment: $N_BLOCK blocks, $REACH_BP bp of T2T reachable from hg19"

# ---------------------------------------------------------------- optional: hg19's own bad regions
LIFTED_BP=0
: > "$OUT/extra.bed"
if [[ -n "$HG19EX" ]]; then
    command -v liftOver >/dev/null || { echo "ERROR: liftOver not found on PATH (needed by --hg19-exclude)" >&2; exit 1; }
    [[ -s "$HG19EX" ]] || { echo "ERROR: --hg19-exclude not found or empty: $HG19EX" >&2; exit 1; }
    [[ -s "$FWDCHAIN" ]] || { echo "ERROR: --fwd-chain not found or empty: $FWDCHAIN" >&2; exit 1; }
    awk -F'\t' 'BEGIN{OFS="\t"} /^(#|track|browser)/ {next} NF >= 3 { print $1, $2, $3, "x" NR }' "$HG19EX" > "$OUT/hg19ex.src.bed"
    IN_N=$(wc -l < "$OUT/hg19ex.src.bed")
    liftOver "$OUT/hg19ex.src.bed" "$FWDCHAIN" "$OUT/hg19ex.t2t.bed" "$OUT/hg19ex.unmapped" 2> "$OUT/liftover.log" \
      || { echo "ERROR: liftOver failed on --hg19-exclude; see $OUT/liftover.log" >&2; exit 1; }
    OUT_N=$(wc -l < "$OUT/hg19ex.t2t.bed")
    (( OUT_N > 0 )) || { echo "ERROR: none of the $IN_N hg19 exclusion regions lifted to T2T." \
        "Is --fwd-chain really the hg19-referenced chain?" >&2; exit 1; }
    cut -f1-3 "$OUT/hg19ex.t2t.bed" >> "$OUT/extra.bed"
    LIFTED_BP=$(sort -k1,1 -k2,2n "$OUT/hg19ex.t2t.bed" | bedtools merge -i - | awk '{s += $3 - $2} END{print s + 0}')
    log "hg19 exclusion set: $IN_N regions in, $OUT_N lifted, $LIFTED_BP bp on T2T"
fi

UNREP_BP=0
if [[ -n "$UNREP" ]]; then
    [[ -s "$UNREP" ]] || { echo "ERROR: --unreportable not found or empty: $UNREP" >&2; exit 1; }
    awk -F'\t' 'BEGIN{OFS="\t"} /^(#|track|browser)/ {next} NF >= 3 { print $1, $2, $3 }' "$UNREP" >> "$OUT/extra.bed"
    UNREP_BP=$(awk -F'\t' '/^(#|track|browser)/ {next} NF >= 3 {print $1"\t"$2"\t"$3}' "$UNREP" \
               | sort -k1,1 -k2,2n | bedtools merge -i - | awk '{s += $3 - $2} END{print s + 0}')
    log "unreportable set: $UNREP_BP bp"
fi

# ---------------------------------------------------------------- blacklist = not reachable, plus the extras
bedtools complement -i "$OUT/reachable_t2t.bed" -g "$OUT/t2t.sizes.sorted" > "$OUT/unreachable.bed"
if [[ -s "$OUT/extra.bed" ]]; then
    cat "$OUT/unreachable.bed" "$OUT/extra.bed" | sort -k1,1 -k2,2n \
      | awk -F'\t' 'BEGIN{OFS="\t"} NR==FNR { L[$1]; next } ($1 in L)' "$OUT/t2t.sizes.sorted" - \
      | bedtools merge -i - > "$OUT/$BLF"
else
    cp "$OUT/unreachable.bed" "$OUT/$BLF"
fi
BL_BP=$(awk '{s += $3 - $2} END{print s + 0}' "$OUT/$BLF")
BL_N=$(wc -l < "$OUT/$BLF")
KEPT_BP=$(( GENOME_BP - BL_BP ))
(( BL_BP < GENOME_BP )) || { echo "ERROR: the blacklist covers the whole genome; nothing would survive." >&2; exit 1; }
(( KEPT_BP > 0 )) || { echo "ERROR: no T2T sequence survives the blacklist." >&2; exit 1; }

{ printf 'metric\tvalue\n'
  printf 't2t_total_bp\t%s\n' "$GENOME_BP"
  printf 'alignment_blocks\t%s\n' "$N_BLOCK"
  printf 'min_block_bp\t%s\n' "$MINBLOCK"
  printf 'reciprocal_best_reachable_bp\t%s\n' "$REACH_BP"
  printf 'hg19_exclusion_lifted_bp\t%s\n' "$LIFTED_BP"
  printf 'unreportable_bp\t%s\n' "$UNREP_BP"
  printf 'blacklist_intervals\t%s\n' "$BL_N"
  printf 'blacklist_bp\t%s\n' "$BL_BP"
  printf 'usable_bp\t%s\n' "$KEPT_BP"
  printf 'usable_fraction\t%s\n' "$(awk -v a="$KEPT_BP" -v b="$GENOME_BP" 'BEGIN{printf "%.4f", (b ? a / b : 0)}')"
  printf 'chain\t%s\n' "$CHAIN"
} > "$OUT/${BUILD}_reach_summary.tsv"

rm -f "$OUT/reach.raw.bed" "$OUT/reach.clipped.bed" "$OUT/unreachable.bed" "$OUT/extra.bed" \
      "$OUT/chain.tnames" "$OUT/sizes.names" "$OUT/hg19ex.src.bed" "$OUT/t2t.sizes.sorted"
log "usable: $KEPT_BP bp of $GENOME_BP ($(awk -v a="$KEPT_BP" -v b="$GENOME_BP" 'BEGIN{printf "%.1f%%", 100*a/b}'))"
publish_dir "$OUT" "$OUT_FINAL"
OUT="$OUT_FINAL"
log_outputs "$OUT/$BLF" "$OUT/reachable_t2t.bed" "$OUT/${BUILD}_reach_summary.tsv"
