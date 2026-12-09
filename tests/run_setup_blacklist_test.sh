#!/usr/bin/env bash
# The two blacklist builders (setup/), on fixtures whose right answer is arithmetic. Needs bedtools and liftOver:
#   pixi run -e test bash tests/run_setup_blacklist_test.sh [workdir]
set -euo pipefail
T="$(cd "$(dirname "$0")" && pwd)"; HERE="$T/.."
for t in bedtools liftOver; do command -v "$t" >/dev/null || { echo "$t not found on PATH" >&2; exit 1; }; done
D="${1:-$T/tmp/test_blacklist}"; rm -rf "$D"; mkdir -p "$D"; cd "$D"
export CGAS_PROJECT_DIR="$PWD"        # setup logs go to ./logs

printf 'chr1\t10000\nchr2\t5000\n' > t2t.sizes
val() { awk -F'\t' -v k="$2" '$1 == k {print $2}' "$1"; }
want() { if ! diff <(cat "$1") <(printf '%s\n' "$2") > /dev/null; then
    echo "FAIL $1:" >&2; echo "--- got"; cat "$1"; echo "--- want"; printf '%s\n' "$2"; exit 1; fi; }

# ---------------------------------------------------------------- blacklist 1: reachability from a chain
# One hs1-referenced chain on chr1 with three blocks, one on chr2 with a single block. Target coords are
# 0-based half-open already, so the blocks ARE the answer:
#   chr1 tStart=100, blocks 200 (dt 50), 150 (dt 30), 220  -> 100-300, 350-500, 530-750
#   chr2 tStart=0,   block 300                             -> 0-300
# reachable = 200+150+220+300 = 870 bp of 15000; blacklist = 14130 bp
{ printf 'chain 1000 chr1 10000 + 100 750 chrA 8000 + 50 640 1\n200 50 40\n150 30 20\n220\n\n'
  printf 'chain 900 chr2 5000 + 0 300 chrB 4000 - 10 310 2\n300\n\n'; } > hs1.hg19.rbest.chain

bash "$HERE/setup/make_blacklist_reach.sh" --chain hs1.hg19.rbest.chain --sizes t2t.sizes --outdir one > one.log 2>&1
want one/reachable_t2t.bed "$(printf 'chr1\t100\t300\nchr1\t350\t500\nchr1\t530\t750\nchr2\t0\t300')"
want one/blacklist_hg19_unreachable.bed "$(printf 'chr1\t0\t100\nchr1\t300\t350\nchr1\t500\t530\nchr1\t750\t10000\nchr2\t300\t5000')"
[ "$(val one/hg19_reach_summary.tsv reciprocal_best_reachable_bp)" = 870 ] || { echo "FAIL: reachable bp" >&2; exit 1; }
[ "$(val one/hg19_reach_summary.tsv blacklist_bp)" = 14130 ] || { echo "FAIL: blacklist bp" >&2; exit 1; }
[ "$(val one/hg19_reach_summary.tsv usable_fraction)" = "0.0580" ] || { echo "FAIL: usable fraction" >&2; exit 1; }
echo "[test] hg19 reach: chain blocks parsed exactly; blacklist is their complement"

# --min-block drops the short block: 150 bp block goes, leaving 200+220+300 = 720
bash "$HERE/setup/make_blacklist_reach.sh" --chain hs1.hg19.rbest.chain --sizes t2t.sizes --outdir minb \
     --min-block 200 > minb.log 2>&1
[ "$(val minb/hg19_reach_summary.tsv reciprocal_best_reachable_bp)" = 720 ] || { echo "FAIL: --min-block" >&2; exit 1; }
echo "[test] hg19 reach: --min-block drops short islands of alignment"

# a chain referenced to the OTHER assembly must be refused by name, not silently blacklist everything
printf 'chain 1000 chrA 8000 + 50 640 chr1 10000 + 100 750 1\n590\n\n' > wrong.chain
if bash "$HERE/setup/make_blacklist_reach.sh" --chain wrong.chain --sizes t2t.sizes --outdir wrong > wrong.log 2>&1; then
    echo "FAIL: an hg19-referenced chain was accepted" >&2; exit 1; fi
grep -q "hs1-REFERENCED" wrong.log || { cat wrong.log >&2; exit 1; }
echo "[test] hg19 reach: a chain referenced to the wrong assembly is refused, not silently inverted"

# --hg19-exclude: lift an hg19 artefact region forward and add it. The forward chain maps chrA->chr1
# with chrA:50-640 -> chr1:100-690, so chrA:150-250 lands at chr1:200-300, inside reachable space.
printf 'chain 1000 chrA 8000 + 50 640 chr1 10000 + 100 690 1\n590\n\n' > hg19.hs1.rbest.chain
printf 'chrA\t150\t250\n' > hg19_bad.bed
bash "$HERE/setup/make_blacklist_reach.sh" --chain hs1.hg19.rbest.chain --sizes t2t.sizes --outdir withex \
     --hg19-exclude hg19_bad.bed --fwd-chain hg19.hs1.rbest.chain > withex.log 2>&1
[ "$(val withex/hg19_reach_summary.tsv hg19_exclusion_lifted_bp)" = 100 ] || { cat withex.log >&2; echo "FAIL: lifted bp" >&2; exit 1; }
# that 100 bp was reachable before, so the blacklist grows by exactly 100
[ "$(val withex/hg19_reach_summary.tsv blacklist_bp)" = 14230 ] || { echo "FAIL: blacklist did not grow by the lifted set" >&2; exit 1; }
echo "[test] hg19 reach: an hg19 artefact region is lifted forward and added to the blacklist"

# ---------------------------------------------------------------- blacklist 2: union of T2T problem sets
# excluderanges 0-200 and 400-500; gaps 9000-10000; rdna 450-600 (overlaps excluderanges by 50)
printf 'chr1\t0\t200\nchr1\t400\t500\n' > exr.bed
printf 'chr1\t9000\t10000\n'            > gaps.bed
printf 'chr1\t450\t600\n'               > rdna.bed
bash "$HERE/setup/make_blacklist_t2t_problem.sh" --sizes t2t.sizes --outdir two \
     --add excluderanges=exr.bed --add gaps=gaps.bed --add rdna=rdna.bed > two.log 2>&1
want two/blacklist_t2t_problematic.bed "$(printf 'chr1\t0\t200\nchr1\t400\t600\nchr1\t9000\t10000')"
row() { awk -F'\t' -v k="$2" '$1 == k {print $3"\t"$4}' "$1"; }
[ "$(row two/t2t_problem_summary.tsv excluderanges)" = "$(printf '300\t300')" ] || { echo "FAIL: excluderanges row" >&2; exit 1; }
[ "$(row two/t2t_problem_summary.tsv gaps)" = "$(printf '1000\t1000')" ] || { echo "FAIL: gaps row" >&2; exit 1; }
# rdna is 150 bp but only 100 of it is new (450-500 already covered)
[ "$(row two/t2t_problem_summary.tsv rdna)" = "$(printf '150\t100')" ] || { echo "FAIL: rdna overlap accounting" >&2; exit 1; }
[ "$(row two/t2t_problem_summary.tsv MERGED)" = "$(printf '1400\t1400')" ] || { echo "FAIL: merged bp" >&2; exit 1; }
# the source file keeps provenance in column 4
grep -q "$(printf 'chr1\t450\t600\trdna')" two/t2t_problem_sources.bed || { echo "FAIL: provenance column" >&2; exit 1; }
echo "[test] t2t problem: sources merged, and each one's double-counted bp reported separately"

# a source whose contigs are not in the run is an error, not an empty contribution
printf 'chrZ\t0\t100\n' > alien.bed
if bash "$HERE/setup/make_blacklist_t2t_problem.sh" --sizes t2t.sizes --outdir alien --add x=alien.bed > alien.log 2>&1; then
    echo "FAIL: a source on unknown contigs was accepted" >&2; exit 1; fi
grep -q "none of its" alien.log || { cat alien.log >&2; exit 1; }
# and a missing file stops the run unless you say otherwise
if bash "$HERE/setup/make_blacklist_t2t_problem.sh" --sizes t2t.sizes --outdir miss --add x=nope.bed > miss.log 2>&1; then
    echo "FAIL: a missing source was accepted" >&2; exit 1; fi
bash "$HERE/setup/make_blacklist_t2t_problem.sh" --sizes t2t.sizes --outdir miss2 --allow-missing \
     --add x=nope.bed --add gaps=gaps.bed > miss2.log 2>&1
[ "$(val miss2/t2t_problem_summary.tsv '#usable_bp')" = 14000 ] || { echo "FAIL: --allow-missing" >&2; exit 1; }
echo "[test] t2t problem: an off-contig source fails, a missing source fails unless --allow-missing"

# ---------------------------------------------------------------- the two are independent and composable
cat one/blacklist_hg19_unreachable.bed two/blacklist_t2t_problematic.bed \
  | sort -k1,1 -k2,2n | bedtools merge -i - > combined.bed
C_BP=$(awk '{s += $3 - $2} END{print s + 0}' combined.bed)
[ "$C_BP" -ge 14130 ] || { echo "FAIL: the union is smaller than one of its parts" >&2; exit 1; }
[ "$C_BP" -le 15000 ] || { echo "FAIL: the union exceeds the genome" >&2; exit 1; }
echo "[test] the two blacklists combine to $C_BP bp without exceeding the genome"
