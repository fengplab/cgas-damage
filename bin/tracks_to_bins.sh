#!/usr/bin/env bash
# Read the external bigWig tracks over the confidently liftable source tiles and write one value per T2T bin,
# ready to join onto the bin table as covariates. Pipeline process TRACKS_TO_BINS.
#
#   tracks_to_bins.sh --sizes FILE --bin-size N --lift-src FILE --lift-t2t FILE --tracks FILE --bigwig-dir DIR
#                     --outdir DIR [--blacklist FILE ...] [--min-tile-frac F]
#
#   --sizes FILE       T2T genome.sizes in canonical names (the pipeline's annot/genome.sizes)
#   --bin-size N       bin size of the bin table (bp)
#   --lift-src FILE    confident_src.bed from setup/liftover_confident.sh (source-assembly tiles, named t<N>)
#   --lift-t2t FILE    confident_t2t.bed (where each of those tiles lands on T2T, same names, canonical contigs)
#   --tracks FILE      TSV: column 1 a short track name, column 2 one or more bigWigs (comma-separated, ADDED per
#                      tile: the plus- and minus-strand files of one experiment). Lines starting with # are skipped.
#   --bigwig-dir DIR   bigWig paths in --tracks are relative to this directory
#   --blacklist FILE   T2T BED (canonical names), repeatable. A confident tile that overlaps any blacklisted base is
#                      dropped before mapping, so a bin with no remaining tile gets NA. Counts are logged per file.
#   --outdir DIR
#
# The signal is never lifted. Each bigWig is read on its own assembly over the source tiles, and the value is carried
# to where the tile lands on T2T. A bin that no confident tile reaches gets NA, not 0: no data and no signal are
# different things. A tile on a contig the bigWig does not have is likewise NA for that track (bigWigAverageOverBed
# would report 0 there), so absent contigs never pass for "no damage".
#
# Coordinates: every file here is BED, 0-based half-open, and stays so; no conversion is applied.
#
# Output: <outdir>/external_bins.tsv     chrom, bin (0-based index = start / bin size), one column per track,
#                                         confident_frac (share of the bin covered by confident tiles)
#         <outdir>/tracks_summary.tsv    per track: tiles read, tiles NA (absent contig), bins with a value
#         <outdir>/blacklist_summary.tsv per blacklist: tiles dropped
set -euo pipefail
export LC_ALL=C
SIZES=""; W=""; SRC=""; T2T=""; TRACKS=""; BWDIR=""; OUT=""; BLS=()
while (( $# )); do
    case "$1" in
        --sizes) SIZES="${2:?}"; shift 2 ;;
        --bin-size) W="${2:?}"; shift 2 ;;
        --lift-src) SRC="${2:?}"; shift 2 ;;
        --lift-t2t) T2T="${2:?}"; shift 2 ;;
        --tracks) TRACKS="${2:?}"; shift 2 ;;
        --bigwig-dir) BWDIR="${2:?}"; shift 2 ;;
        --blacklist) BLS+=("${2:?}"); shift 2 ;;
        --outdir) OUT="${2:?}"; shift 2 ;;
        -h|--help) sed -n '2,30p' "${BASH_SOURCE[0]}"; exit 0 ;;
        *) echo "ERROR: unknown option $1" >&2; exit 2 ;;
    esac
done
for v in SIZES W SRC T2T TRACKS BWDIR OUT; do
    [[ -n "${!v}" ]] || { echo "ERROR: a required option is missing ($v); see --help" >&2; exit 2; }
done
[[ "$W" =~ ^[0-9]+$ && "$W" -ge 10 ]] || { echo "ERROR: --bin-size must be a whole number >= 10" >&2; exit 2; }
for f in "$SIZES" "$SRC" "$T2T" "$TRACKS"; do [[ -s "$f" ]] || { echo "ERROR: not found or empty: $f" >&2; exit 1; }; done
for t in bigWigAverageOverBed bigWigInfo bedtools awk; do command -v "$t" > /dev/null || { echo "ERROR: $t not on PATH" >&2; exit 1; }; done
mkdir -p "$OUT"
log() { printf '[%s] %s\n' "$(date +%H:%M:%S)" "$*" >&2; }
T="$OUT/tmp"; mkdir -p "$T"

# ---------------------------------------------------------------- the confident map, checked against this genome
sort -k1,1 "$SIZES" > "$T/genome.sizes"
cut -f1 "$T/genome.sizes" > "$T/contigs"
N_SRC=$(wc -l < "$SRC"); N_T2T=$(wc -l < "$T2T")
(( N_SRC == N_T2T )) || { echo "ERROR: $SRC ($N_SRC tiles) and $T2T ($N_T2T) differ; they must come from the same liftover run" >&2; exit 1; }
awk -F'\t' 'NR==FNR { k[$1]; next } ($1 in k)' "$T/contigs" "$T2T" | cut -f1-4 | sort -k1,1 -k2,2n > "$T/t2t.bed"
N_ON=$(wc -l < "$T/t2t.bed")
log "confident tiles: $N_T2T, of which $N_ON on contigs of this genome"
# contig names must agree: a map in another naming would leave every bin NA
(( N_ON * 2 >= N_T2T )) || { echo "ERROR: only $N_ON of $N_T2T confident tiles are on contigs named in $SIZES." \
    "The liftover map and the pipeline use different contig names (compare: $(cut -f1 "$T2T" | sort -u | head -3 | tr '\n' ' ')" \
    "vs $(head -3 "$T/contigs" | tr '\n' ' '))" >&2; exit 1; }

# ---------------------------------------------------------------- blacklists: drop tiles that touch them
printf 'blacklist\tintervals\ttiles_before\ttiles_dropped\ttiles_after\n' > "$OUT/blacklist_summary.tsv"
i=0
for bl in ${BLS[@]+"${BLS[@]}"}; do
    i=$((i + 1))
    [[ -s "$bl" ]] || { echo "ERROR: blacklist not found or empty: $bl" >&2; exit 1; }
    awk -F'\t' 'BEGIN{OFS="\t"} /^(#|track|browser)/ {next} NF >= 3 {print $1, $2, $3}' "$bl" \
      | awk -F'\t' 'NR==FNR { k[$1]; next } ($1 in k)' "$T/contigs" - | sort -k1,1 -k2,2n > "$T/bl.$i.bed"
    [[ -s "$T/bl.$i.bed" ]] || { echo "ERROR: $bl has no interval on a contig of $SIZES (contig naming?)" >&2; exit 1; }
    before=$(wc -l < "$T/t2t.bed")
    bedtools intersect -v -a "$T/t2t.bed" -b "$T/bl.$i.bed" -sorted -g "$T/genome.sizes" > "$T/t2t.next"
    mv "$T/t2t.next" "$T/t2t.bed"
    after=$(wc -l < "$T/t2t.bed")
    printf '%s\t%s\t%s\t%s\t%s\n' "$(basename "$bl")" "$(wc -l < "$T/bl.$i.bed" | tr -d ' ')" "$before" "$((before - after))" "$after" \
        >> "$OUT/blacklist_summary.tsv"
    log "blacklist $(basename "$bl"): $((before - after)) of $before tiles dropped"
done
[[ -s "$T/t2t.bed" ]] || { echo "ERROR: no confident tile survives the blacklists" >&2; exit 1; }
# the source tiles that are still in play
cut -f4 "$T/t2t.bed" | sort > "$T/keep.names"
sort -k4,4 "$SRC" | join -1 4 -2 1 -t $'\t' - "$T/keep.names" -o 1.1,1.2,1.3,1.4 | sort -k1,1 -k2,2n > "$T/src.bed"
[[ "$(wc -l < "$T/src.bed")" -eq "$(wc -l < "$T/t2t.bed")" ]] || { echo "ERROR: tile names of $SRC and $T2T do not match" >&2; exit 1; }

# ---------------------------------------------------------------- bins and their confident coverage
bedtools makewindows -g "$T/genome.sizes" -w "$W" | sort -k1,1 -k2,2n > "$T/bins.bed"
N_BIN=$(wc -l < "$T/bins.bed")
bedtools merge -i "$T/t2t.bed" > "$T/conf.merged.bed"
# coverage's last column is the covered fraction of the bin
bedtools coverage -a "$T/bins.bed" -b "$T/conf.merged.bed" -sorted -g "$T/genome.sizes" \
  | awk 'BEGIN{OFS="\t"} {print $1, $2, $3, $NF}' > "$T/acc.bed"
log "$N_BIN bins of $W bp"

# ---------------------------------------------------------------- one track at a time
printf 'track\tbigwigs\ttiles\ttiles_na_absent_contig\tbins_with_value\n' > "$OUT/tracks_summary.tsv"
HEAD="chrom\tbin"
NT=0
while IFS=$'\t' read -r name bw _rest; do
    [[ -z "${name// }" || "$name" == \#* ]] && continue
    [[ "$name" =~ ^[A-Za-z0-9_.-]+$ ]] || { echo "ERROR: track name '$name' may contain only letters, digits, _ . -" >&2; exit 1; }
    NT=$((NT + 1))
    IFS=',' read -r -a RAW <<< "$bw"
    : > "$T/$name.tabs"
    : > "$T/$name.absent"
    for f in "${RAW[@]}"; do
        f="${f#"${f%%[![:space:]]*}"}"; f="${f%"${f##*[![:space:]]}"}"
        [[ "$f" = /* ]] || f="$BWDIR/$f"
        [[ -s "$f" ]] || { echo "ERROR: track '$name': bigWig not found: $f" >&2; exit 1; }
        # tiles on contigs this bigWig does not have: NA for the track, never 0
        bigWigInfo -chroms "$f" | awk 'NF == 3 && $1 !~ /:$/ {print $1}' | sort -u > "$T/bw.contigs"
        [[ -s "$T/bw.contigs" ]] || { echo "ERROR: bigWigInfo -chroms listed no contig for $f" >&2; exit 1; }
        awk -F'\t' 'NR==FNR { k[$1]; next } !($1 in k) {print $4}' "$T/bw.contigs" "$T/src.bed" >> "$T/$name.absent"
        bigWigAverageOverBed "$f" "$T/src.bed" "$T/$name.tab"
        # columns: name size covered sum mean0 mean -> mean0 (uncovered bases count as 0: an events-per-base density)
        cat "$T/$name.tab" >> "$T/$name.tabs"
        rm -f "$T/$name.tab"
    done
    sort -u "$T/$name.absent" > "$T/$name.absent.u"
    N_ABS=$(wc -l < "$T/$name.absent.u")
    awk -F'\t' 'BEGIN{OFS="\t"}
        FILENAME == ARGV[1] { na[$1]; next }
        FILENAME == ARGV[2] { if (!($1 in na)) v[$1] += $5; next }
        ($4 in v) { print $1, $2, $3, v[$4] }' "$T/$name.absent.u" "$T/$name.tabs" "$T/t2t.bed" > "$T/$name.t2t.bedgraph"
    # mean over the tiles in each bin; -null NA (accepted by bedtools 2.31.1, though not in its -h text; checked in the
    # build session) marks bins with no tile
    bedtools map -a "$T/acc.bed" -b "$T/$name.t2t.bedgraph" -c 4 -o mean -null NA -sorted -g "$T/genome.sizes" \
        > "$T/acc.next"
    mv "$T/acc.next" "$T/acc.bed"
    NB=$(awk -F'\t' '$NF != "NA"' "$T/acc.bed" | wc -l | tr -d ' ')
    printf '%s\t%s\t%s\t%s\t%s\n' "$name" "${#RAW[@]}" "$(wc -l < "$T/src.bed" | tr -d ' ')" "$N_ABS" "$NB" >> "$OUT/tracks_summary.tsv"
    log "track $name: ${#RAW[@]} bigWig(s), $N_ABS tile(s) on contigs absent from a bigWig (NA), $NB bins with a value"
    (( NB > 0 )) || { echo "ERROR: track $name has a value in no bin; check that its bigWigs are on the liftover's source assembly" >&2; exit 1; }
    HEAD="$HEAD\t$name"
    rm -f "$T/$name.tabs" "$T/$name.absent" "$T/$name.absent.u" "$T/$name.t2t.bedgraph"
done < "$TRACKS"
(( NT > 0 )) || { echo "ERROR: no usable track in $TRACKS" >&2; exit 1; }

# chrom, bin index, the track columns, then confident_frac last
{ printf '%b\tconfident_frac\n' "$HEAD"
  awk -v bs="$W" 'BEGIN{OFS="\t"} {
        line = $1 "\t" int($2 / bs)
        for (i = 5; i <= NF; i++) line = line "\t" $i
        print line "\t" $4 }' "$T/acc.bed"
} > "$OUT/external_bins.tsv.tmp"
N_ANY=$(awk -F'\t' 'NR > 1 { for (i = 3; i < NF; i++) if ($i != "NA") { n++; break } } END{print n + 0}' "$OUT/external_bins.tsv.tmp")
(( N_ANY > 0 )) || { echo "ERROR: no bin carries data for any track" >&2; exit 1; }
mv "$OUT/external_bins.tsv.tmp" "$OUT/external_bins.tsv"
log "wrote $OUT/external_bins.tsv: $N_BIN bins, $NT track(s), $N_ANY bins with data for at least one track"
rm -rf "$T"
