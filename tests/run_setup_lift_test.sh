#!/usr/bin/env bash
# setup/liftover_confident.sh and bin/tracks_to_bins.sh on a hand-built fixture whose right answer is arithmetic.
# Needs liftOver, bedtools, bigWigAverageOverBed, bigWigInfo and bedGraphToBigWig on PATH:
#   pixi run -e test bash tests/run_setup_lift_test.sh [workdir]
#
# The fixture: a source assembly chrA of 10000 bp, of which chrA:0-6000 corresponds to chr1:1000-7000 on a T2T
# stand-in of 12000 bp. Tiles are 1000 bp, so 6 of the 10 source tiles can be placed and 4 cannot. A bigWig
# carries the value 10 over chrA:0-3000 and nothing elsewhere.
set -euo pipefail
T="$(cd "$(dirname "$0")" && pwd)"; HERE="$T/.."
for t in liftOver bedtools bigWigAverageOverBed bigWigInfo bedGraphToBigWig; do
    command -v "$t" >/dev/null || { echo "$t not found on PATH" >&2; exit 1; }
done
D="${1:-$T/tmp/test_lift}"
rm -rf "$D"; mkdir -p "$D/cr/work/annot"
cd "$D"
D="$PWD"
export CGAS_PROJECT_DIR="$D"          # setup logs go to $D/logs

printf 'chrA\t10000\n' > src.sizes
printf 'chr1\t12000\n' > cr/work/annot/genome.sizes
printf 'chr1\tchr1\n'   > cr/work/annot/chrom_alias.tsv

# forward: chrA:0-6000 -> chr1:1000-7000, one ungapped block
printf 'chain 1000 chrA 10000 + 0 6000 chr1 12000 + 1000 7000 1\n6000\n\n' > fwd.chain
# an honest reverse chain, and a broken one that sends chr1:4000-7000 back to chrA:7000-10000
printf 'chain 1000 chr1 12000 + 1000 7000 chrA 10000 + 0 6000 1\n6000\n\n' > back.chain
{ printf 'chain 1000 chr1 12000 + 1000 4000 chrA 10000 + 0 3000 1\n3000\n\n'
  printf 'chain 1000 chr1 12000 + 4000 7000 chrA 10000 + 7000 10000 2\n3000\n\n'; } > back_bad.chain

printf 'chrA\t0\t3000\t10\n' > src.bg
bedGraphToBigWig src.bg src.sizes src.bw
printf 'dmg\tsrc.bw\n' > tracks.tsv
printf 'dmg2\tsrc.bw,src.bw\n' > tracks2.tsv
printf 'chrA\t0\t2500\teuchrom1\nchrA\t4000\t5500\teuchrom2\n' > eu.bed

want() {  # want <file> <expected literal, newline-separated>
    if ! diff <(cat "$1") <(printf '%s\n' "$2") > /dev/null; then
        echo "FAIL $1:" >&2; echo "--- got"; cat "$1"; echo "--- want"; printf '%s\n' "$2"; exit 1
    fi
}
val() { awk -F'\t' -v k="$2" '$1 == k {print $2}' "$1"; }

# ---------------------------------------------------------------- one way: uniqueness and length only
bash "$HERE/setup/liftover_confident.sh" --t2t-sizes cr/work/annot/genome.sizes --alias cr/work/annot/chrom_alias.tsv --chain fwd.chain --src-sizes src.sizes --outdir one \
     --tile 1000 > one.log 2>&1
grep -q "WARNING: NO round trip" one.log || { echo "FAIL: no warning about the missing round trip" >&2; exit 1; }
[ "$(val one/liftover_summary.tsv source_tiles)" = 10 ] || { echo "FAIL: source_tiles" >&2; exit 1; }
[ "$(val one/liftover_summary.tsv confident_tiles)" = 6 ] || { echo "FAIL: confident_tiles" >&2; exit 1; }
[ "$(val one/liftover_summary.tsv confident_fraction)" = "0.5000" ] || { echo "FAIL: confident_fraction" >&2; exit 1; }
want one/liftover_blacklist.bed "$(printf 'chr1\t0\t1000\nchr1\t7000\t12000')"
[ "$(val one/liftover_summary.tsv t2t_bp_hit_by_several_tiles)" = 0 ] || { echo "FAIL: t2t_bp_hit_by_several_tiles" >&2; exit 1; }
echo "[test] liftover, one way: 6 of 10 tiles confident, half of T2T, blacklist is the rest"
# the run is logged, with versions and outputs, and left nothing half-written
L=$(ls "$D"/logs/liftover_confident_*.log | head -n 1)
grep -q "^liftOver  *502" "$L" && grep -q "^-- outputs" "$L" && grep -q "exit status 0" "$L" \
    || { echo "FAIL: setup log incomplete: $L" >&2; cat "$L" >&2; exit 1; }
! ls -d one.tmp.* > /dev/null 2>&1 || { echo "FAIL: a scratch directory was left behind" >&2; exit 1; }
echo "[test] liftover: one log in logs/ with tool versions and outputs; no scratch directory left"
# the old --crossrun form still works
bash "$HERE/setup/liftover_confident.sh" --crossrun cr --chain fwd.chain --src-sizes src.sizes --outdir oldform --tile 1000 > oldform.log 2>&1
[ "$(val oldform/liftover_summary.tsv confident_tiles)" = 6 ] || { echo "FAIL: --crossrun form" >&2; exit 1; }
# --primary-only on a source with no primary chromosome stops instead of producing an empty map
if bash "$HERE/setup/liftover_confident.sh" --crossrun cr --chain fwd.chain --src-sizes src.sizes --outdir prim \
        --tile 1000 --primary-only > prim.log 2>&1; then echo "FAIL: --primary-only with no primary contig was accepted" >&2; exit 1; fi
grep -q "no source contig left" prim.log || { cat prim.log >&2; exit 1; }
[ ! -e prim ] || { echo "FAIL: a failed run left an output directory" >&2; exit 1; }
echo "[test] liftover: --crossrun still accepted; --primary-only refuses a map with nothing to tile, and writes nothing"

# ---------------------------------------------------------------- round trip: the broken half is refused
bash "$HERE/setup/liftover_confident.sh" --t2t-sizes cr/work/annot/genome.sizes --alias cr/work/annot/chrom_alias.tsv --chain fwd.chain --src-sizes src.sizes --outdir recip \
     --tile 1000 --back-chain back_bad.chain --annot euchromatin=eu.bed > recip.log 2>&1
[ "$(val recip/liftover_summary.tsv confident_tiles)" = 3 ] || { echo "FAIL: confident_tiles with a bad back chain" >&2; exit 1; }
[ "$(val recip/liftover_summary.tsv confident_fraction)" = "0.2500" ] || { echo "FAIL: confident_fraction" >&2; exit 1; }
want recip/liftover_blacklist.bed "$(printf 'chr1\t0\t1000\nchr1\t4000\t12000')"
# an honest back chain must keep everything the one-way run kept
bash "$HERE/setup/liftover_confident.sh" --t2t-sizes cr/work/annot/genome.sizes --alias cr/work/annot/chrom_alias.tsv --chain fwd.chain --src-sizes src.sizes --outdir good \
     --tile 1000 --back-chain back.chain > good.log 2>&1
[ "$(val good/liftover_summary.tsv confident_tiles)" = 6 ] || { echo "FAIL: an honest back chain dropped tiles" >&2; exit 1; }
echo "[test] liftover, round trip: a back chain that sends tiles elsewhere halves the confident set; an honest one does not"

# ---------------------------------------------------------------- the annotation came across and was clipped
want recip/annot_euchromatin_t2t.bed "$(printf 'chr1\t1000\t3500\teuchrom1')"
[ "$(val recip/annot_euchromatin_summary.tsv features_in)" = 2 ] || { echo "FAIL: features_in" >&2; exit 1; }
[ "$(val recip/annot_euchromatin_summary.tsv features_out_after_confident_clip)" = 1 ] || { echo "FAIL: features_out" >&2; exit 1; }
echo "[test] annotation liftover: the feature outside the confident set is dropped, not kept whole"

# ---------------------------------------------------------------- the track lands on the right bins
TB=(--sizes cr/work/annot/genome.sizes --bin-size 1000 --lift-src recip/confident_src.bed --lift-t2t recip/confident_t2t.bed)
bash "$HERE/bin/tracks_to_bins.sh" "${TB[@]}" --tracks tracks.tsv --bigwig-dir "$PWD" --outdir bins > bins.log 2>&1
want bins/external_bins.tsv "$(printf 'chrom\tbin\tdmg\tconfident_frac
chr1\t0\tNA\t0.0000000
chr1\t1\t10\t1.0000000
chr1\t2\t10\t1.0000000
chr1\t3\t10\t1.0000000
chr1\t4\tNA\t0.0000000
chr1\t5\tNA\t0.0000000
chr1\t6\tNA\t0.0000000
chr1\t7\tNA\t0.0000000
chr1\t8\tNA\t0.0000000
chr1\t9\tNA\t0.0000000
chr1\t10\tNA\t0.0000000
chr1\t11\tNA\t0.0000000')"
echo "[test] tracks to bins: the 3 confident bins carry the signal, the other 9 are NA and not 0"

# two bigWigs on one line are added (the plus/minus strand pair)
bash "$HERE/bin/tracks_to_bins.sh" "${TB[@]}" --tracks tracks2.tsv --bigwig-dir "$PWD" --outdir bins2 > bins2.log 2>&1
[ "$(awk -F'\t' '$2 == 1 {print $3}' bins2/external_bins.tsv)" = 20 ] || { echo "FAIL: the strand pair was not summed" >&2; exit 1; }
echo "[test] tracks to bins: several bigWigs on one line are summed per tile"

# a missing bigWig is an error, not an empty column
printf 'x\tnope.bw\n' > tracks_bad.tsv
if bash "$HERE/bin/tracks_to_bins.sh" "${TB[@]}" --tracks tracks_bad.tsv --bigwig-dir "$PWD" --outdir bad > bad.log 2>&1; then
    echo "FAIL: a missing bigWig was accepted" >&2; exit 1
fi
grep -q "bigWig not found" bad.log || { cat bad.log >&2; exit 1; }
echo "[test] tracks to bins: a missing bigWig stops the run"

# a blacklist removes the tiles it touches: bin 2 (chr1:2000-3000) becomes NA, the others keep their value
printf 'chr1\t2500\t2600\n' > bl.bed
bash "$HERE/bin/tracks_to_bins.sh" "${TB[@]}" --tracks tracks.tsv --bigwig-dir "$PWD" --blacklist bl.bed --outdir blk > blk.log 2>&1
[ "$(awk -F'\t' '$2 == 2 {print $3}' blk/external_bins.tsv)" = NA ] || { echo "FAIL: blacklisted bin kept a value" >&2; exit 1; }
[ "$(awk -F'\t' '$2 == 1 {print $3}' blk/external_bins.tsv)" = 10 ] || { echo "FAIL: blacklist removed too much" >&2; exit 1; }
echo "[test] tracks to bins: a blacklisted tile's bin becomes NA, its neighbours keep their value"

# a map in another contig naming is refused, not turned into an all-NA table
sed 's/^chr1/1/' recip/confident_t2t.bed > t2t_other_names.bed
if bash "$HERE/bin/tracks_to_bins.sh" --sizes cr/work/annot/genome.sizes --bin-size 1000 --lift-src recip/confident_src.bed \
        --lift-t2t t2t_other_names.bed --tracks tracks.tsv --bigwig-dir "$PWD" --outdir names > names.log 2>&1; then
    echo "FAIL: a liftover map in other contig names was accepted" >&2; exit 1; fi
grep -q "different contig names" names.log || { cat names.log >&2; exit 1; }
echo "[test] tracks to bins: a contig-name mismatch between the map and the genome stops the run"

# an option-shaped path is refused by name
if bash "$HERE/setup/fetch_external.sh" --outdir --outdir --build hg19 --go > dash.log 2>&1; then
    echo "FAIL: an option-shaped path was accepted" >&2; exit 1; fi
grep -q "which is an option, not a path" dash.log || { cat dash.log >&2; exit 1; }
if bash "$HERE/setup/liftover_confident.sh" --crossrun --chain fwd.chain --src-sizes src.sizes --outdir x \
        > stray.log 2>&1; then echo "FAIL: a stray argument was accepted" >&2; exit 1; fi
grep -q "unknown option" stray.log || { cat stray.log >&2; exit 1; }
echo "[test] an option-shaped path or a stray argument is refused by name"
echo "PASS"
