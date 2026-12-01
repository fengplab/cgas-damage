#!/usr/bin/env bash
# Pull the external data for the cGAS DNA-damage comparison onto the cluster: the 22 processed bigWigs of GSE82213
# (Damage-seq and XR-seq, cisplatin and oxaliplatin adducts and their repair), the liftOver chain to T2T-CHM13v2.0
# and the source assembly's chrom.sizes. No reads are downloaded: the raw FASTQs are not needed for this analysis.
#
#   pixi run -e setup fetch-external --outdir <dir> --build hg19|hg38          # dry run: lists what it would fetch
#   pixi run -e setup fetch-external --outdir <dir> --build hg19|hg38 --go     # download
#
# One-off setup step: cluster, login node, run from the project directory on BeeGFS. The download is a few GB;
# running it on the login node despite the 1 GB login-node guideline is the project owner's decision
# (2026-12-01). Log: <project dir>/logs/fetch_external_<YYYYmmdd-HHMMSS>.log
#
# --outdir takes a path; no storage root is hardcoded. The bigWigs are inputs, so NFS is the right place for them
# (read-only afterwards). The chain and chrom.sizes are small and go next to them.
#
# USE --build hg19. The paper's SI (Hu et al., PNAS 2016, 10.1073/pnas.1614430113) states that both the Damage-seq
# and the XR-seq reads were aligned to hg19. --build is still a parameter and is still not taken on trust: every
# bigWig's own chromosome sizes are compared against the chrom.sizes of the build you named, and the script exits
# non-zero on the first mismatch. A file that fails that check is telling you something about the deposit.
set -euo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/lib_setup.sh"

OUTDIR=""; BUILD=""; GO=0; RETRIES=10
while [ $# -gt 0 ]; do
    case "$1" in
        --outdir) OUTDIR="$2"; shift 2 ;;
        --build)  BUILD="$2";  shift 2 ;;
        --retries) RETRIES="$2"; shift 2 ;;
        --go)     GO=1; shift ;;
        -h|--help) sed -n '2,24p' "$0"; exit 0 ;;
        *) echo "unknown option: $1" >&2; exit 2 ;;
    esac
done
[ -n "$OUTDIR" ] || { echo "--outdir is required" >&2; exit 2; }
# a value starting with "-" means an option was read as a path (e.g. "--outdir --build hg19"): say so here
# rather than letting it reach mkdir, which reports it as an unrecognized option of its own
case "$OUTDIR" in
    -*) echo "--outdir got '$OUTDIR', which is an option, not a path. Check the order of the arguments." >&2; exit 2 ;;
esac
case "$BUILD" in
    hg19|hg38) ;;
    *) echo "--build must be hg19 or hg38 (the assembly the GSE82213 bigWigs were made on)" >&2; exit 2 ;;
esac

GEO_SUPPL="https://ftp.ncbi.nlm.nih.gov/geo/series/GSE82nnn/GSE82213/suppl"
UCSC="https://hgdownload.soe.ucsc.edu/goldenPath"
CHAIN_URL="$UCSC/$BUILD/liftOver/${BUILD}ToHs1.over.chain.gz"
SIZES_URL="$UCSC/$BUILD/bigZips/${BUILD}.chrom.sizes"
# Reciprocal-best chains: each region's best alignment one way is also the best back, so the mapping is 1:1 by
# construction. 03 uses them for both directions and make_blacklist_hg19_reach.sh reads the hs1-referenced one.
# Verified to exist for hg19; the hg38 directory is UNVERIFIED, so a failed fetch warns rather than stopping.
case "$BUILD" in hg38) RB_DIR="$UCSC/hs1/vsHg38/reciprocalBest" ;; *) RB_DIR="$UCSC/hs1/vsHg19/reciprocalBest" ;; esac
RB_FWD="${BUILD}.hs1.rbest.chain.gz"      # target = $BUILD: the chain liftOver takes to go $BUILD -> T2T
RB_BACK="hs1.${BUILD}.rbest.chain.gz"     # target = hs1:    the round-trip chain

# GSE82213 processed signal, 25 bp fixed-step, normalised, one bigWig per strand. Names as deposited:
#   HL   = GM12878 (lymphoblastoid; SI Table S3), NOT HeLa    NHF1 = normal human fibroblast
#   CPD / 64 = UV photoproducts (CPD, 6-4PP)   CisP = cisplatin   OxP = oxaliplatin   unD = undamaged control
#   vitro = naked DNA treated in vitro (the sequence-preference control)
#   XR    = excision-repair sequencing (what was repaired); the rest are Damage-seq (where the adduct is)
BW="
GSE82213_HLCisP_merged_4nt_sorted_PLUSNORM_fixedStep_25.bw
GSE82213_HLCisP_merged_4nt_sorted_MINUSNORM_fixedStep_25.bw
GSE82213_HLCisPvitro_merged_sorted_PLUSNORM_fixedStep_25.bw
GSE82213_HLCisPvitro_merged_sorted_MINUSNORM_fixedStep_25.bw
GSE82213_HLOxP_merged_sorted_PLUSNORM_fixedStep_25.bw
GSE82213_HLOxP_merged_sorted_MINUSNORM_fixedStep_25.bw
GSE82213_HLunD_merged_sorted_PLUSNORM_fixedStep_25.bw
GSE82213_HLunD_merged_sorted_MINUSNORM_fixedStep_25.bw
GSE82213_OXP_XR_Rep2_PLUS_UNIQUE_NORM_fixedStep_25.bw
GSE82213_OXP_XR_Rep2_MINUS_UNIQUE_NORM_fixedStep_25.bw
GSE82213_HLCPD_merged_4nt_sorted_PLUS_NORM_fixedStep_25.bw
GSE82213_HLCPD_merged_4nt_sorted_MINUS_NORM_fixedStep_25.bw
GSE82213_HLCPDvitro_merged_sorted_PLUS_NORM_fixedStep_25.bw
GSE82213_HLCPDvitro_merged_sorted_MINUS_NORM_fixedStep_25.bw
GSE82213_HL64_merged_4nt_sorted_PLUS_NORM_fixedStep_25.bw
GSE82213_HL64_merged_4nt_sorted_MINUS_NORM_fixedStep_25.bw
GSE82213_HL64vitro_merged_sorted_PLUS_NORM_fixedStep_25.bw
GSE82213_HL64vitro_merged_sorted_MINUS_NORM_fixedStep_25.bw
GSE82213_NHF1CPD_merged_4nt_sorted_PLUS_NORM_fixedStep_25.bw
GSE82213_NHF1CPD_merged_4nt_sorted_MINUS_NORM_fixedStep_25.bw
GSE82213_NHF164_merged_4nt_sorted_PLUS_NORM_fixedStep_25.bw
GSE82213_NHF164_merged_4nt_sorted_MINUS_NORM_fixedStep_25.bw
"
N_BW=$(printf '%s\n' $BW | wc -l | tr -d ' ')

if [ "$GO" -eq 0 ]; then
    echo "DRY RUN. Nothing is downloaded. Add --go to fetch."
    echo
    echo "destination : $OUTDIR"
    echo "bigWigs     : $N_BW files from $GEO_SUPPL"
    echo "chain       : $CHAIN_URL"
    echo "chrom.sizes : $SIZES_URL"
    echo "rbest pair  : $RB_DIR/{$RB_FWD,$RB_BACK}"
    echo
    echo "Size: GEO does not publish per-file sizes this script can read without downloading, so the total is not"
    echo "known in advance. 25 bp fixed-step bigWigs of a human genome run tens to a few hundred MB each, so expect"
    echo "a few GB for all $N_BW. Each file is fetched with curl -C -, so an interrupted run resumes."
    echo
    printf '%s\n' $BW | sed "s#^#  $GEO_SUPPL/#"
    exit 0
fi

start_log fetch_external --outdir "$OUTDIR" --build "$BUILD" --go
log_versions curl python3
PYTHON=python3
echo "pyBigWig               $("$PYTHON" -c 'import pyBigWig; print(pyBigWig.__version__)')"
SHA=sha256sum

mkdir -p -- "$OUTDIR/bigwig" "$OUTDIR/liftover" "$OUTDIR/logs"
echo "[$(date -u +%FT%TZ)] destination $OUTDIR, source assembly $BUILD"

get() {   # get <url> <path>; resumable, retried, and never leaves a half file where the next step would read it
    url="$1"; dst="$2"
    if [ -s "$dst" ]; then echo "  have $(basename "$dst")"; return 0; fi
    echo "  get $(basename "$dst")"
    curl -fL -C - --retry "$RETRIES" --retry-delay 5 --retry-connrefused -o "$dst.part" "$url"
    mv "$dst.part" "$dst"
}

echo "[$(date -u +%FT%TZ)] chain and chrom.sizes"
get "$CHAIN_URL" "$OUTDIR/liftover/${BUILD}ToHs1.over.chain.gz"
get "$SIZES_URL" "$OUTDIR/liftover/${BUILD}.chrom.sizes"

echo "[$(date -u +%FT%TZ)] reciprocal-best chains"
mkdir -p -- "$OUTDIR/chains"
RB_OK=1
for f in "$RB_FWD" "$RB_BACK" md5sum.txt; do
    # errexit is suspended inside a function called from 'if !', so a 404 here warns instead of stopping the run
    if ! get "$RB_DIR/$f" "$OUTDIR/chains/$f"; then
        rm -f "$OUTDIR/chains/$f.part"
        echo "  WARNING: could not fetch $RB_DIR/$f" >&2
        RB_OK=0
    fi
done
if [ "$RB_OK" -eq 1 ] && [ -s "$OUTDIR/chains/md5sum.txt" ]; then
    ( cd "$OUTDIR/chains" && grep -E "($RB_FWD|$RB_BACK)\$" md5sum.txt > .want.md5 \
      && md5sum -c .want.md5 && rm -f .want.md5 ) \
      || { echo "ERROR: the reciprocal-best chains failed their md5 check" >&2; exit 1; }
fi
if [ "$RB_OK" -eq 1 ]; then
    gzip -t "$OUTDIR/chains/$RB_FWD" "$OUTDIR/chains/$RB_BACK"
    echo "  reciprocal-best pair in $OUTDIR/chains"
else
    cat >&2 <<MSG
  The reciprocal-best chains are not available. setup/liftover_confident.sh still runs with
    --chain $OUTDIR/liftover/${BUILD}ToHs1.over.chain.gz
  but WITHOUT --back-chain there is no round-trip test, so a tile that lifts to a paralogue with a
  plausible length still counts as confident. It warns loudly when that happens.
MSG
fi
gzip -t "$OUTDIR/liftover/${BUILD}ToHs1.over.chain.gz"
SIZES="$OUTDIR/liftover/${BUILD}.chrom.sizes"
awk 'NF != 2 || $2 !~ /^[0-9]+$/ { print "chrom.sizes is not <name>\t<length>: line " NR > "/dev/stderr"; exit 1 }' "$SIZES"
echo "  chrom.sizes: $(wc -l < "$SIZES" | tr -d ' ') contigs"

echo "[$(date -u +%FT%TZ)] $N_BW bigWigs"
for f in $BW; do get "$GEO_SUPPL/$f" "$OUTDIR/bigwig/$f"; done

# Every bigWig must open, carry data, and agree with the named assembly on every contig they share. A bigWig built
# on another build shares contig names but not their lengths, so this catches a wrong --build on the first file.
echo "[$(date -u +%FT%TZ)] checking the bigWigs against ${BUILD}.chrom.sizes"
printf '%s\n' $BW | sed "s#^#$OUTDIR/bigwig/#" > "$OUTDIR/logs/bw.list"
"$PYTHON" -c '
import sys
import pyBigWig
sizes_file, list_file = sys.argv[1], sys.argv[2]
sizes = {}
for line in open(sizes_file):
    f = line.split()
    if len(f) == 2:
        sizes[f[0]] = int(f[1])
n = 0
for path in open(list_file).read().split():
    bw = pyBigWig.open(path)
    if bw is None:
        sys.exit("%s: not a readable bigWig" % path)
    ch = bw.chroms()
    if not ch:
        sys.exit("%s: the bigWig header lists no contigs" % path)
    shared = [c for c in ch if c in sizes]
    bad = ["%s %d vs %d" % (c, ch[c], sizes[c]) for c in shared if ch[c] != sizes[c]]
    if bad:
        sys.exit("%s: contig lengths disagree with the named assembly, so these bigWigs are on another build:\n  "
                 % path + "\n  ".join(bad[:5]))
    if not shared:
        sys.exit("%s: no contig name is shared with %s" % (path, sizes_file))
    hdr = bw.header()
    if not hdr.get("nBasesCovered"):
        sys.exit("%s: the bigWig covers no bases" % path)
    bw.close()
    n += 1
print("  %d bigWigs open, cover data, and agree with the assembly on every shared contig" % n)
' "$SIZES" "$OUTDIR/logs/bw.list"

# GEO publishes no checksum file for these supplementary files that this script can rely on, so record what was
# actually fetched. Re-running the script on another machine and diffing this file is the reproducibility check.
echo "[$(date -u +%FT%TZ)] recording sizes and sha256"
( cd "$OUTDIR" && $SHA bigwig/*.bw liftover/* > logs/sha256.txt.part && mv logs/sha256.txt.part logs/sha256.txt )
{
    printf 'file\tbytes\tsha256\n'
    while read -r h p; do printf '%s\t%s\t%s\n' "$p" "$(wc -c < "$OUTDIR/$p" | tr -d ' ')" "$h"; done < "$OUTDIR/logs/sha256.txt"
} > "$OUTDIR/external_manifest.tsv"
rm -f "$OUTDIR/logs/bw.list"

cat <<MSG

[$(date -u +%FT%TZ)] done.
  bigWigs            $OUTDIR/bigwig            ($N_BW files)
  reciprocal-best    $OUTDIR/chains
  chain              $OUTDIR/liftover/${BUILD}ToHs1.over.chain.gz
  source chrom.sizes $OUTDIR/liftover/${BUILD}.chrom.sizes
  what was fetched   $OUTDIR/external_manifest.tsv

Next: setup/liftover_confident.sbatch, with
  --chain      $OUTDIR/chains/$RB_FWD
  --back-chain $OUTDIR/chains/$RB_BACK
  --src-sizes  $OUTDIR/liftover/${BUILD}.chrom.sizes
(fall back to --chain $OUTDIR/liftover/${BUILD}ToHs1.over.chain.gz, no --back-chain, if the rbest pair
is missing above)
MSG
log_outputs "$OUTDIR/external_manifest.tsv" "$OUTDIR/bigwig" "$OUTDIR/liftover"
