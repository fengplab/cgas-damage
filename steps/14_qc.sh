#!/usr/bin/env bash
# Step 14: mappability (the per-base track the bin table stratifies on).
#  Single-copy k-mer mappability with k = qc.mappability_k (GenMap, both strands, 0 mismatches; or a supplied
#  bedGraph, qc.mappability_bedgraph), converted to per-base mappability and summarised for every CenSat class
#  and every peak (bin/qc_mappability.py). Reuses work/peaks and work/annot from step 01.
#   work/qc/censat_mappability_hist.tsv, peak_mappability.tsv.gz, mappability_k<k>.bedgraph.gz
# The insert-size, array-position and peak-shape QC that used to follow fed only the virus report and were
# removed with it.
source "$1"; source "$(dirname "$0")/../bin/lib.sh"
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
[[ "$QC_ENABLED" == "1" ]] || { log "qc.enabled is false; skipping"; exit 0; }
Q="$WORK/qc"; mkdir -p "$Q"
G=$(genome_file)
CEN="$WORK/annot/censat.class.bed"

# GenMap's -O is an output FOLDER when several FASTA files were indexed, but a file-name PREFIX when only
# one was (the usual case): it then writes <prefix>.bedgraph (or .bg in some versions) next to it.
find_genmap_output() {
    local p="$Q/genmap_k$QC_K" f
    for f in "$p.bedgraph" "$p.bg" "$p".*.bedgraph "$p".*.bg "$p"/*.bedgraph "$p"/*.bg; do
        [[ -s "$f" ]] && { echo "$f"; return 0; }
    done
    return 0
}

# ---------------------------------------------------------------- 1. mappability
if [[ ! -s "$Q/censat_mappability_hist.tsv" || ! -s "$Q/peak_mappability.tsv.gz" || "$Q/peak_mappability.tsv.gz" -ot "$WORK/peaks/peak_stats.tsv" ]]; then
    BG="$QC_MAPPABILITY_BEDGRAPH"
    if [[ -z "$BG" ]]; then
        BG=$(find_genmap_output)
        if [[ -z "$BG" ]]; then
            command -v genmap >/dev/null || { log "ERROR: genmap not found (conda install -c bioconda genmap), or set qc.mappability_bedgraph"; exit 1; }
            IDX="${QC_GENMAP_INDEX:-$Q/genmap_index}"
            if [[ ! -d "$IDX" ]]; then
                log "GenMap: indexing the genome (one-off; reuse it later via qc.genmap_index)"
                genmap index -F "$GENOME_FASTA" -I "$IDX" > "$Q/genmap_index.log" 2>&1
            fi
            log "GenMap: single-copy $QC_K-mers (0 mismatches, both strands)"
            genmap map -K "$QC_K" -E 0 -I "$IDX" -O "$Q/genmap_k$QC_K" -bg -T "$THREADS" > "$Q/genmap_map.log" 2>&1
            BG=$(find_genmap_output)
            if [[ -z "$BG" ]]; then
                log "ERROR: GenMap finished but no bedGraph was found. Contents of $Q:"
                ls -la "$Q" >&2
                log "Last lines of $Q/genmap_map.log:"
                tr '\r' '\n' < "$Q/genmap_map.log" | sed 's/\x1b\[K//g' | grep -v '^Progress' | tail -5 >&2
                exit 1
            fi
        else
            log "GenMap: reusing $BG"
        fi
    fi
    log "per-base mappability from $BG"
    python3 "$ROOT/bin/qc_mappability.py" --bedgraph "$BG" --alias "$WORK/annot/chrom_alias.tsv" --sizes "$G" \
        --k "$QC_K" --censat "$CEN" --peaks-dir "$WORK/peaks" --outdir "$Q" $([[ "$QC_WRITE_TRACK" == "1" ]] && echo --track)
else
    log "mappability: reusing $Q/peak_mappability.tsv.gz"
fi
log "mappability done: $Q"
