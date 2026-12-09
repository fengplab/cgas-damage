#!/usr/bin/env bash
# Build a confident liftOver map from the external tracks' assembly (hg38 or hg19) to T2T, and the
# blacklist of T2T regions that cannot be reached confidently.
#
#   sbatch setup/liftover_confident.sbatch --t2t-sizes FILE --alias FILE --chain FILE --src-sizes FILE --outdir DIR [options]
#   (or directly: pixi run -e setup liftover-map ...; it needs more memory than a login node allows)
#
# One-off setup step. Its outputs (confident_src.bed, confident_t2t.bed) are inputs of the pipeline
# (params.lift_confident_src / params.lift_confident_t2t). Log: <project dir>/logs/liftover_confident_<time>.log
#
#   --t2t-sizes FILE   T2T chrom.sizes in the pipeline's canonical names (chr1..chrY, chrM): the pipeline
#                      publishes it as annot/genome.sizes, and a crossrun run has it as work/annot/genome.sizes
#   --alias FILE       two columns, any contig name -> canonical name (the pipeline's annot/chrom_alias.tsv);
#                      used to rename the chain's T2T contig names
#   --crossrun DIR     instead of --t2t-sizes and --alias: an older crossrun output directory holding
#                      work/annot/genome.sizes and work/annot/chrom_alias.tsv
#   --chain FILE       source-to-T2T chain, e.g. hg38ToHs1.over.chain.gz from
#                      https://hgdownload.soe.ucsc.edu/goldenPath/hg38/liftOver/
#                      (hg19ToHs1.over.chain.gz for hg19 tracks)
#   --src-sizes FILE   chrom.sizes of the SOURCE assembly (hg38 or hg19)
#   --outdir DIR       where the map and the blacklist are written
#   --tile N           source tile size in bp (default 100). Finer = a sharper confidence map and a
#                      slower, larger run
#   --min-match F      liftOver -minMatch (default 0.95, liftOver's own default)
#   --max-len-ratio F  reject a tile whose lifted length differs from its source length by more than
#                      this fraction (default 0.1)
#   --back-chain FILE  optional T2T-to-source chain. When given, every tile is lifted back and must
#                      return to within --min-recip of where it started. This is the stronger test;
#                      without it the script falls back to uniqueness and length only, and says so.
#   --min-recip F      overlap fraction required of the round trip (default 0.9, needs --back-chain)
#   --primary-only     tile only the primary source chromosomes (chr1-22, chrX, chrY; also without "chr").
#                      Off by default (the map used so far tiled every contig of the source chrom.sizes).
#                      hg19 also lists _hap/_random/chrUn contigs; when the chain places them, a T2T position
#                      can receive a tile from chr6 and from chr6_*_hap*. liftover_summary.tsv reports how
#                      much T2T sequence is hit by more than one confident tile, so the effect can be judged.
#   --annot NAME=FILE  optional, repeatable: a BED of annotated regions in the SOURCE assembly (for
#                      example the euchromatic intervals the external data covers) to carry onto T2T
#                      through this same map. The BED is lifted with the same --min-match and then
#                      clipped to the confident set, so no lifted feature reaches into blacklisted
#                      sequence. Written as annot_NAME_t2t.bed, with annot_NAME_summary.tsv giving
#                      the bp in, the bp out and what was lost.
#
# Outputs in --outdir:
#   confident_src.bed        source-assembly tiles that survived, named t<N>
#   confident_t2t.bed        where each surviving tile lands on T2T, same names
#   liftover_blacklist.bed   T2T regions NOT confidently reachable: the exclusion set
#   liftover_summary.tsv     counts at every filter, and the fraction of T2T covered
#   annot_NAME_t2t.bed       each --annot BED on T2T, clipped to the confident set (0-based half-open
#                            in, 0-based half-open out: BED throughout, no conversion)
#
# A tile is dropped when liftOver cannot place it, places it more than once (a safety check: liftOver writes
# one output per input unless -multiple is given, which is not used here, so this rarely removes anything), changes its length by
# more than --max-len-ratio, or (with --back-chain) does not come back to where it started. The
# blacklist is the complement of what survived, so it also covers T2T sequence that simply does not
# exist in the source assembly, which is most of the satellite compartment.
set -euo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/lib_setup.sh"
ARGS=("$@")

CROSSRUN=""; CHAIN=""; SRC_SIZES=""; OUT=""; TILE=100; MINMATCH=0.95; MAXLEN=0.1; BACK=""; MINRECIP=0.9
T2T_SIZES=""; ALIAS=""; PRIMARY=0
ANNOTS=()
while (( $# )); do
    case "$1" in
        --crossrun) CROSSRUN="${2:?}"; shift 2 ;;
        --t2t-sizes) T2T_SIZES="${2:?}"; shift 2 ;;
        --alias) ALIAS="${2:?}"; shift 2 ;;
        --primary-only) PRIMARY=1; shift ;;
        --chain) CHAIN="${2:?}"; shift 2 ;;
        --src-sizes) SRC_SIZES="${2:?}"; shift 2 ;;
        --outdir) OUT="${2:?}"; shift 2 ;;
        --tile) TILE="${2:?}"; shift 2 ;;
        --min-match) MINMATCH="${2:?}"; shift 2 ;;
        --max-len-ratio) MAXLEN="${2:?}"; shift 2 ;;
        --annot) ANNOTS+=("${2:?}"); shift 2 ;;
        --back-chain) BACK="${2:?}"; shift 2 ;;
        --min-recip) MINRECIP="${2:?}"; shift 2 ;;
        -h|--help) sed -n '2,50p' "${BASH_SOURCE[0]}"; exit 0 ;;
        *) echo "ERROR: unknown option $1" >&2; exit 2 ;;
    esac
done
if [[ -n "$CROSSRUN" ]]; then
    T2T_SIZES="${T2T_SIZES:-$CROSSRUN/work/annot/genome.sizes}"
    ALIAS="${ALIAS:-$CROSSRUN/work/annot/chrom_alias.tsv}"
fi
for v in T2T_SIZES ALIAS CHAIN SRC_SIZES OUT; do
    [[ -n "${!v}" ]] || { echo "ERROR: --$(printf "%s" "${v,,}" | tr _ -) is required (try --help)" >&2; exit 2; }
    # a value starting with "-" means an option was read as a path; fail here, not deep inside a tool
    [[ "${!v}" != -* ]] || { echo "ERROR: --${v,,} got '${!v}', which is an option, not a path." "  Check the order of the arguments." >&2; exit 2; }
done
[[ -s "$CHAIN" ]] || { echo "ERROR: chain file not found: $CHAIN" >&2; exit 1; }
[[ -s "$SRC_SIZES" ]] || { echo "ERROR: source chrom.sizes not found: $SRC_SIZES" >&2; exit 1; }
[[ -s "$T2T_SIZES" ]] || { echo "ERROR: T2T sizes not found: $T2T_SIZES" >&2; exit 1; }
[[ -s "$ALIAS" ]] || { echo "ERROR: alias table not found: $ALIAS" >&2; exit 1; }
start_log liftover_confident "${ARGS[@]}"
log_versions liftOver bedtools
OUT_FINAL="$OUT"; OUT="$(stage_dir "$OUT_FINAL")"
log() { printf '[%s] %s\n' "$(date +%H:%M:%S)" "$*" >&2; }

# ---------------------------------------------------------------- tile the source assembly
log "tiling the source assembly at ${TILE} bp"
if (( PRIMARY )); then
    awk '$1 ~ /^(chr)?([0-9]+|X|Y)$/' "$SRC_SIZES" > "$OUT/src.sizes"
    log "--primary-only: $(wc -l < "$OUT/src.sizes") of $(wc -l < "$SRC_SIZES") source contigs tiled"
else
    cp "$SRC_SIZES" "$OUT/src.sizes"
fi
[[ -s "$OUT/src.sizes" ]] || { echo "ERROR: no source contig left to tile" >&2; exit 1; }
bedtools makewindows -g "$OUT/src.sizes" -w "$TILE" \
  | awk 'BEGIN{OFS="\t"} {print $1, $2, $3, "t" NR}' > "$OUT/src_tiles.bed"
N_TILE=$(wc -l < "$OUT/src_tiles.bed")
log "$N_TILE source tiles"

# ---------------------------------------------------------------- forward lift
log "lifting to T2T (minMatch=$MINMATCH)"
liftOver -minMatch="$MINMATCH" "$OUT/src_tiles.bed" "$CHAIN" "$OUT/fwd.bed" "$OUT/fwd.unmapped" 2> "$OUT/liftover.log" \
  || { echo "ERROR: liftOver failed; see $OUT/liftover.log" >&2; exit 1; }
N_FWD=$(wc -l < "$OUT/fwd.bed")
log "$N_FWD tiles placed"

# drop names that landed more than once: an ambiguous tile is not a confident one
awk '{c[$4]++} END{for (n in c) if (c[n] > 1) print n}' "$OUT/fwd.bed" | sort > "$OUT/multi.names"
N_MULTI=$(wc -l < "$OUT/multi.names")
sort -k4,4 "$OUT/fwd.bed" > "$OUT/fwd.sorted"
join -v1 -1 4 -2 1 "$OUT/fwd.sorted" "$OUT/multi.names" -o 1.1,1.2,1.3,1.4 -t $'\t' > "$OUT/uniq.bed"
N_UNIQ=$(wc -l < "$OUT/uniq.bed")
(( N_UNIQ + N_MULTI == N_FWD )) || { echo "ERROR: $N_UNIQ unique + $N_MULTI multi != $N_FWD placed tiles" >&2; exit 1; }
log "$N_MULTI tiles placed more than once and dropped; $N_UNIQ remain"

# length must be preserved: a tile that stretches or collapses is not comparable
awk -v tile="$TILE" -v maxr="$MAXLEN" 'BEGIN{OFS="\t"} { d = ($3 - $2) - tile; if (d < 0) d = -d; if (d <= maxr * tile) print }' \
    "$OUT/uniq.bed" > "$OUT/len_ok.bed"
N_LEN=$(wc -l < "$OUT/len_ok.bed")
log "$N_LEN tiles keep their length within ${MAXLEN}"

# ---------------------------------------------------------------- reciprocal check
if [[ -n "$BACK" ]]; then
    [[ -s "$BACK" ]] || { echo "ERROR: back chain not found: $BACK" >&2; exit 1; }
    log "lifting back to the source assembly for the round-trip test"
    liftOver -minMatch="$MINMATCH" "$OUT/len_ok.bed" "$BACK" "$OUT/back.bed" "$OUT/back.unmapped" 2>> "$OUT/liftover.log" \
      || { echo "ERROR: liftOver (back) failed; see $OUT/liftover.log" >&2; exit 1; }
    # a tile passes when its round trip overlaps where it started by >= --min-recip of the tile
    sort -k4,4 "$OUT/back.bed" > "$OUT/back.sorted"
    sort -k4,4 "$OUT/src_tiles.bed" > "$OUT/src.sorted"
    join -1 4 -2 4 -t $'\t' "$OUT/back.sorted" "$OUT/src.sorted" -o 1.1,1.2,1.3,0,2.1,2.2,2.3 \
      | awk -v minr="$MINRECIP" -v tile="$TILE" 'BEGIN{OFS="\t"}
          $1 == $5 { s = ($2 > $6 ? $2 : $6); e = ($3 < $7 ? $3 : $7); if (e - s >= minr * tile) print $4 }' \
      | sort > "$OUT/recip.names"
    N_RECIP=$(wc -l < "$OUT/recip.names")
    sort -k4,4 "$OUT/len_ok.bed" > "$OUT/len_ok.sorted"
    join -1 4 -2 1 -t $'\t' "$OUT/len_ok.sorted" "$OUT/recip.names" -o 1.1,1.2,1.3,1.4 > "$OUT/confident_t2t.unsorted"
    RECIP_NOTE="round trip required"
    log "$N_RECIP tiles returned to within ${MINRECIP} of where they started"
else
    cp "$OUT/len_ok.bed" "$OUT/confident_t2t.unsorted"
    N_RECIP="NA"
    RECIP_NOTE="NO round trip: --back-chain was not given, so a tile that lifts to the wrong place with good length is still counted as confident"
    log "WARNING: $RECIP_NOTE"
fi

sort -k1,1 -k2,2n "$OUT/confident_t2t.unsorted" > "$OUT/confident_t2t.bed"
N_OK=$(wc -l < "$OUT/confident_t2t.bed")
cut -f4 "$OUT/confident_t2t.bed" | sort > "$OUT/ok.names"
sort -k4,4 "$OUT/src_tiles.bed" \
  | join -1 4 -2 1 -t $'\t' - "$OUT/ok.names" -o 1.1,1.2,1.3,1.4 \
  | sort -k1,1 -k2,2n > "$OUT/confident_src.bed"
log "$N_OK tiles confident"
(( N_OK > 0 )) || { echo "ERROR: no tile survived the filters. Check that the chain matches the source assembly." >&2; exit 1; }

# ---------------------------------------------------------------- blacklist = everything else on T2T
# T2T contig naming follows the pipeline (canonical names), so the chain's UCSC names are translated first.
awk -F'\t' 'NR==FNR { a[$1] = $2; next } { if ($1 in a) $1 = a[$1]; print }' OFS='\t' "$ALIAS" "$OUT/confident_t2t.bed" \
  > "$OUT/confident_t2t.renamed.bed"
cut -f1 "$T2T_SIZES" | sort > "$OUT/t2t.contigs"
awk -F'\t' 'NR==FNR { k[$1]; next } ($1 in k)' "$OUT/t2t.contigs" "$OUT/confident_t2t.renamed.bed" \
  | sort -k1,1 -k2,2n > "$OUT/confident_t2t.final.bed"
LOST=$(( $(wc -l < "$OUT/confident_t2t.renamed.bed") - $(wc -l < "$OUT/confident_t2t.final.bed") ))
(( LOST == 0 )) || log "WARNING: $LOST confident interval(s) are on contigs absent from $T2T_SIZES and were dropped"
[[ -s "$OUT/confident_t2t.final.bed" ]] || { echo "ERROR: no confident tile is on a contig of $T2T_SIZES; the chain's names do not match the alias table" >&2; exit 1; }

# From here on confident_t2t.bed IS the renamed, size-filtered set: 04 maps it directly onto bins built
# from the same genome.sizes, so the two must agree on contig names and contigs.
mv "$OUT/confident_t2t.final.bed" "$OUT/confident_t2t.bed"
cut -f4 "$OUT/confident_t2t.bed" | sort > "$OUT/ok.names"
sort -k4,4 "$OUT/confident_src.bed" \
  | join -1 4 -2 1 -t $'\t' - "$OUT/ok.names" -o 1.1,1.2,1.3,1.4 \
  | sort -k1,1 -k2,2n > "$OUT/confident_src.filtered.bed"
mv "$OUT/confident_src.filtered.bed" "$OUT/confident_src.bed"
N_OK=$(wc -l < "$OUT/confident_t2t.bed")
[[ "$N_OK" -eq "$(wc -l < "$OUT/confident_src.bed")" ]] \
  || { echo "ERROR: confident_src.bed and confident_t2t.bed hold different numbers of tiles" >&2; exit 1; }

sort -k1,1 "$T2T_SIZES" > "$OUT/t2t.sizes.sorted"
bedtools merge -i "$OUT/confident_t2t.bed" > "$OUT/confident_merged.bed"
bedtools complement -i "$OUT/confident_merged.bed" -g "$OUT/t2t.sizes.sorted" > "$OUT/liftover_blacklist.bed"

COV=$(awk '{s += $3 - $2} END{print s + 0}' "$OUT/confident_merged.bed")
TOT=$(awk '{s += $2} END{print s + 0}' "$T2T_SIZES")
BL=$(awk '{s += $3 - $2} END{print s + 0}' "$OUT/liftover_blacklist.bed")
# T2T sequence hit by more than one confident tile (two source places carried to one T2T place)
MULTI_BP=$(bedtools genomecov -i "$OUT/confident_t2t.bed" -g "$OUT/t2t.sizes.sorted" -bg \
           | awk '$4 > 1 {s += $3 - $2} END{print s + 0}')
log "T2T bp covered by more than one confident tile: $MULTI_BP"

{ printf 'metric\tvalue\n'
  printf 'source_tiles\t%s\n' "$N_TILE"
  printf 'placed_by_liftover\t%s\n' "$N_FWD"
  printf 'dropped_multi_mapping\t%s\n' "$N_MULTI"
  printf 'kept_unique\t%s\n' "$N_UNIQ"
  printf 'kept_length_within_%s\t%s\n' "$MAXLEN" "$N_LEN"
  printf 'kept_reciprocal\t%s\n' "$N_RECIP"
  printf 'confident_tiles\t%s\n' "$N_OK"
  printf 'confident_t2t_bp\t%s\n' "$COV"
  printf 't2t_total_bp\t%s\n' "$TOT"
  printf 'confident_fraction\t%s\n' "$(awk -v a="$COV" -v b="$TOT" 'BEGIN{ printf "%.4f", (b ? a / b : 0) }')"
  printf 'blacklist_bp\t%s\n' "$BL"
  printf 't2t_bp_hit_by_several_tiles\t%s\n' "$MULTI_BP"
  printf 'primary_only\t%s\n' "$PRIMARY"
  printf 'tile_bp\t%s\n' "$TILE"
  printf 'min_match\t%s\n' "$MINMATCH"
  printf 'reciprocal\t%s\n' "$RECIP_NOTE"
} > "$OUT/liftover_summary.tsv"

# ---------------------------------------------------------------- annotated regions, carried over
# Each --annot BED is lifted with the same settings as the tiles and then clipped to the confident set.
# An annotation is a claim about where something is, so a feature that only partly survives is reported
# as shortened rather than dropped or silently kept whole.
for spec in ${ANNOTS[@]+"${ANNOTS[@]}"}; do
    case "$spec" in
        *=*) ;;
        *) echo "ERROR: --annot takes NAME=FILE, got '$spec'" >&2; exit 2 ;;
    esac
    aname="${spec%%=*}"; afile="${spec#*=}"
    [[ -n "$aname" && "$aname" != *[^A-Za-z0-9_-]* ]] || { echo "ERROR: --annot name '$aname' must be letters, digits, _ or -" >&2; exit 2; }
    [[ -s "$afile" ]] || { echo "ERROR: --annot $aname: file not found or empty: $afile" >&2; exit 1; }
    log "annotation $aname: lifting $afile"
    awk -F'\t' 'BEGIN{OFS="\t"} /^(#|track|browser)/ {next} NF < 3 { print "ERROR: " FILENAME " line " NR ": fewer than 3 BED columns" > "/dev/stderr"; exit 1 }
                 { print $1, $2, $3, ($4 == "" ? "f" NR : $4) }' "$afile" > "$OUT/annot_$aname.src.bed"
    A_IN_N=$(wc -l < "$OUT/annot_$aname.src.bed")
    A_IN_BP=$(sort -k1,1 -k2,2n "$OUT/annot_$aname.src.bed" | bedtools merge -i - | awk '{s += $3 - $2} END{print s + 0}')
    liftOver -minMatch="$MINMATCH" "$OUT/annot_$aname.src.bed" "$CHAIN" "$OUT/annot_$aname.lifted.bed" \
             "$OUT/annot_$aname.unmapped" 2>> "$OUT/liftover.log" \
      || { echo "ERROR: liftOver failed on annotation $aname; see $OUT/liftover.log" >&2; exit 1; }
    A_LIFT_N=$(wc -l < "$OUT/annot_$aname.lifted.bed")
    # rename the lifted contigs the same way the tiles were renamed, so the output matches the bin table
    if [[ -s "$ALIAS" ]]; then
        awk -F'\t' 'NR==FNR { a[$1] = $2; next } { if ($1 in a) $1 = a[$1]; print }' OFS='\t' \
            "$ALIAS" "$OUT/annot_$aname.lifted.bed" | sort -k1,1 -k2,2n > "$OUT/annot_$aname.renamed.bed"
    else
        sort -k1,1 -k2,2n "$OUT/annot_$aname.lifted.bed" > "$OUT/annot_$aname.renamed.bed"
    fi
    # clip to the confident set: an annotation may not claim ground the map cannot reach
    bedtools intersect -a "$OUT/annot_$aname.renamed.bed" -b "$OUT/confident_merged.bed" \
      | sort -k1,1 -k2,2n > "$OUT/annot_${aname}_t2t.bed"
    A_OUT_N=$(wc -l < "$OUT/annot_${aname}_t2t.bed")
    A_OUT_BP=$(bedtools merge -i "$OUT/annot_${aname}_t2t.bed" | awk '{s += $3 - $2} END{print s + 0}')
    (( A_OUT_N > 0 )) || { echo "ERROR: annotation $aname: nothing survived the liftover and the confident clip." \
        "Either the BED is on a different assembly from the chain, or its contig names are not in $ALIAS." >&2; exit 1; }
    { printf 'metric\tvalue\n'
      printf 'features_in\t%s\n' "$A_IN_N"
      printf 'features_placed_by_liftover\t%s\n' "$A_LIFT_N"
      printf 'features_out_after_confident_clip\t%s\n' "$A_OUT_N"
      printf 'bp_in_merged\t%s\n' "$A_IN_BP"
      printf 'bp_out_merged\t%s\n' "$A_OUT_BP"
      printf 'bp_retained_fraction\t%s\n' "$(awk -v a="$A_OUT_BP" -v b="$A_IN_BP" 'BEGIN{printf "%.4f", (b ? a / b : 0)}')"
      printf 'source_file\t%s\n' "$afile"
      printf 'min_match\t%s\n' "$MINMATCH"
    } > "$OUT/annot_${aname}_summary.tsv"
    log "annotation $aname: $A_IN_N features ($A_IN_BP bp) -> $A_OUT_N ($A_OUT_BP bp, $(awk -v a="$A_OUT_BP" -v b="$A_IN_BP" 'BEGIN{printf "%.1f%%", (b ? 100*a/b : 0)}') of the sequence kept)"
    rm -f "$OUT/annot_$aname.src.bed" "$OUT/annot_$aname.lifted.bed" "$OUT/annot_$aname.renamed.bed"
done

rm -f "$OUT/confident_t2t.renamed.bed" "$OUT/fwd.sorted" "$OUT/uniq.bed" "$OUT/len_ok.sorted" "$OUT/back.sorted" "$OUT/src.sorted" \
      "$OUT/confident_t2t.unsorted" "$OUT/confident_t2t.renamed.bed" "$OUT/t2t.contigs" "$OUT/ok.names"
log "confident: $COV bp of $TOT ($(awk -v a="$COV" -v b="$TOT" 'BEGIN{printf "%.1f%%", 100*a/b}')); blacklist: $BL bp"
rm -f "$OUT/src.sizes" "$OUT/t2t.sizes.sorted"
publish_dir "$OUT" "$OUT_FINAL"
OUT="$OUT_FINAL"
log_outputs "$OUT/confident_src.bed" "$OUT/confident_t2t.bed" "$OUT/liftover_blacklist.bed" "$OUT/liftover_summary.tsv"
