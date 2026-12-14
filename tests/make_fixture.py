#!/usr/bin/env python3
"""Synthetic inputs for an end-to-end pipeline run, small enough for a laptop or the cloud session.

    python3 tests/make_fixture.py OUTDIR

Everything is invented; no real data. The fixture imitates the real layout where it matters:
  - genome FASTA with GenBank-style contig names (CP000001.1 ...), a UCSC chromAlias file mapping them to chr1..,
    a chrom.sizes in FASTA names, and a mitochondrial contig that host_exclude drops
  - CenSat (BED, T2T-style names) and RepeatMasker (BED6+2) annotation; a tandem-repeat satellite array on chr1
  - paired-end BAMs named like nf-core's (<id>.mLb.clN.sorted.bam + .bai): 8 IPs (2 cell lines x 2 drugs x 2
    time points) and one input per cell line, except that cell line A's input sits in two run folders as two
    DIFFERENT BAMs with one file name (as nf-core leaves it): they must stay two libraries, each IP with its own
  - MACS-style narrowPeak files; every peak summit carries a planted motif, so motif discovery has something to find
  - an external "source assembly" (chr1..chr3 + chrUn_test) with plus/minus bigWigs for two tracks: dmg_real, which
    the IP signal is planted to follow (log2 IP/input rises by ~0.5 per SD of the track), and dmg_null, unrelated
  - a confident liftover map that covers chr1 (outside the satellite array) and chr2 only, so chr3 must be NA;
    one tile on chrUn_test, a contig absent from the bigWigs, must be NA too; a blacklist on chr2 drops tiles
  - a crossrun-style config and a sample sheet with explicit paths
Planted answers are written to OUTDIR/expected.json.
"""
import gzip
import json
import os
import shutil
import subprocess
import sys

import numpy as np
import pyBigWig

RNG = np.random.default_rng(20261201)
CHROMS = [("CP000001.1", "chr1", 300_000), ("CP000002.1", "chr2", 300_000), ("CP000003.1", "chr3", 200_000)]
MITO = ("CP000099.1", "chrM", 16_000)
SAT = ("chr1", 100_000, 140_000)            # satellite array on chr1 (canonical coordinates)
MOTIF = "TTGACGTCAGCATGCA"                  # planted at every peak summit
READ = 50
EFFECT = 0.5                                # planted log2 IP/input per SD of dmg_real


def sh(*cmd):
    subprocess.run(cmd, check=True)


def main():
    out = os.path.abspath(sys.argv[1])
    if os.path.exists(out):
        shutil.rmtree(out)
    for d in ("ref", "results/runA", "results/runA2", "results/runB", "external/bigwig", "external/lift", "tmp"):
        os.makedirs(os.path.join(out, d))

    # ---------------------------------------------------------------- genome
    seqs = {}
    for fa_name, canon, L in CHROMS + [MITO]:
        gc = 0.38 + 0.12 * np.sin(np.arange(L) / 9000.0)          # slow GC waves, so GC strata differ
        r = RNG.random(L)
        s = np.where(r < gc / 2, "G", np.where(r < gc, "C", np.where(r < (1 + gc) / 2, "A", "T")))
        seqs[canon] = s
    unit = RNG.choice(list("ACGT"), 171)
    c, a, b = SAT
    reps = (b - a) // 171
    seqs[c][a:a + reps * 171] = np.tile(unit, reps)              # identical copies: unmappable at k = 50
    fa = os.path.join(out, "ref", "genome.fna")
    with open(fa, "w") as fh:
        for fa_name, canon, L in CHROMS + [MITO]:
            fh.write(f">{fa_name} Synthetic organism chromosome {canon[3:]}\n")
            s = "".join(seqs[canon])
            for i in range(0, L, 80):
                fh.write(s[i:i + 80] + "\n")
    sh("samtools", "faidx", fa)
    with open(os.path.join(out, "ref", "genome.fna.sizes"), "w") as fh:
        for fa_name, canon, L in CHROMS + [MITO]:
            fh.write(f"{fa_name}\t{L}\n")
    with open(os.path.join(out, "ref", "chromAlias.txt"), "w") as fh:
        fh.write("# ucsc\tgenbank\trefseq\n")
        for i, (fa_name, canon, L) in enumerate(CHROMS + [MITO]):
            fh.write(f"{canon}\t{fa_name}\tNC_9999{i:02d}.1\n")
    # annotation (FASTA names, as the real bigBeds use)
    fa_of = {canon: n for n, canon, _ in CHROMS + [MITO]}
    with open(os.path.join(out, "ref", "censat.bed"), "w") as fh:
        fh.write(f"{fa_of['chr1']}\t{SAT[1]}\t{SAT[2]}\thor_1_1(S1C1H1L)\t0\t.\n")
        fh.write(f"{fa_of['chr2']}\t50000\t60000\thsat3_2_1\t0\t.\n")
        fh.write(f"{fa_of['chr2']}\t60000\t62000\tct_2_1\t0\t.\n")
    with open(os.path.join(out, "ref", "rmsk.bed"), "w") as fh:
        rows = []
        for canon in ("chr1", "chr2", "chr3"):
            L = dict((c2, L2) for _, c2, L2 in CHROMS)[canon]
            for st in range(5000, L - 2000, 7000):
                cls, fam = (("SINE", "Alu") if st % 2 else ("LINE", "L1"))
                rows.append((fa_of[canon], st, st + 300, f"rep{st}", 0, "+", cls, fam))
        for r in rows:
            fh.write("\t".join(map(str, r)) + "\n")
    with open(os.path.join(out, "ref", "rdna.bed"), "w") as fh:
        fh.write("chr3\t150000\t152000\n")                       # the exclude_bed (rDNA model stand-in)
    with open(os.path.join(out, "ref", "known.meme"), "w") as fh:
        fh.write("MEME version 4\n\nALPHABET= ACGT\n\nstrands: + -\n\n"
                 "Background letter frequencies\nA 0.3 C 0.2 G 0.2 T 0.3\n\n")
        for mid, cons in (("KNOWN1", MOTIF[:10]), ("KNOWN2", "GGGAATTTCC")):
            fh.write(f"MOTIF {mid} {mid}\nletter-probability matrix: alength= 4 w= {len(cons)} nsites= 20 E= 0\n")
            for ch in cons:
                p = [0.04] * 4
                p["ACGT".index(ch)] = 0.88
                fh.write(" ".join(f"{x:.3f}" for x in p) + "\n")
            fh.write("\n")

    # ---------------------------------------------------------------- external tracks (source assembly coordinates)
    # source chr1..chr3 = canonical chr1..chr3 at the same positions (an identity "liftover"), plus chrUn_test
    def smooth_field(L, scale=4000):
        n = L // 1000 + 2
        x = RNG.normal(size=n)
        k = np.exp(-0.5 * (np.arange(-6, 7) / (scale / 1000)) ** 2)
        x = np.convolve(x, k / k.sum(), mode="same")
        return np.interp(np.arange(L), np.arange(n) * 1000, x)
    fields = {}
    for _, canon, L in CHROMS:
        fields[("dmg_real", canon)] = smooth_field(L)
        fields[("dmg_null", canon)] = smooth_field(L)
    allv = np.concatenate([fields[("dmg_real", c)] for _, c, _ in CHROMS])
    mu, sd = allv.mean(), allv.std()
    # make the null field exactly uncorrelated with the planted one (a chance correlation between two smooth fields
    # over a 0.8 Mb genome is large enough to give the null track a visible slope)
    alln = np.concatenate([fields[("dmg_null", c)] for _, c, _ in CHROMS])
    zr = (allv - mu) / sd
    beta = np.dot(alln - alln.mean(), zr) / np.dot(zr, zr)
    for _, canon, _ in CHROMS:
        fields[("dmg_null", canon)] = fields[("dmg_null", canon)] - beta * (fields[("dmg_real", canon)] - mu) / sd
    src_sizes = [(c, L) for _, c, L in CHROMS] + [("chrUn_test", 5000)]
    with open(os.path.join(out, "external", "lift", "src.chrom.sizes"), "w") as fh:
        for c, L in src_sizes:
            fh.write(f"{c}\t{L}\n")
    tracks = []
    for tr in ("dmg_real", "dmg_null"):
        files = []
        for strand in ("PLUS", "MINUS"):
            fn = f"FIX_{tr}_{strand}_fixedStep_25.bw"
            bw = pyBigWig.open(os.path.join(out, "external", "bigwig", fn), "w")
            bw.addHeader([(c, L) for c, L in src_sizes if c != "chrUn_test"])   # chrUn_test absent on purpose
            for _, canon, L in CHROMS:
                v = fields[(tr, canon)][::25][: L // 25]
                dens = np.exp(0.8 * (v - v.mean()) / v.std()) * 0.05 / 2        # events per base, per strand
                bw.addEntries(canon, 0, values=dens.astype(float).tolist(), span=25, step=25)
            bw.close()
            files.append(fn)
        tracks.append((tr, files))
    with open(os.path.join(out, "tracks.tsv"), "w") as fh:
        fh.write("# synthetic tracks\n")
        for tr, files in tracks:
            fh.write(f"{tr}\t{','.join(files)}\n")
    # confident map: 100 bp tiles on chr1 (outside the satellite) and chr2; one chrUn_test tile lands on chr2
    src = open(os.path.join(out, "external", "lift", "confident_src.bed"), "w")
    t2t = open(os.path.join(out, "external", "lift", "confident_t2t.bed"), "w")
    n = 0
    for canon in ("chr1", "chr2"):
        L = dict((c2, L2) for _, c2, L2 in CHROMS)[canon]
        for st in range(0, L, 100):
            if canon == SAT[0] and SAT[1] - 100 < st < SAT[2]:
                continue
            if canon == "chr2" and 280_000 <= st < 280_200:
                continue                                          # replaced by the chrUn_test tiles below
            n += 1
            src.write(f"{canon}\t{st}\t{st + 100}\tt{n}\n")
            t2t.write(f"{canon}\t{st}\t{st + 100}\tt{n}\n")
    for i, st in enumerate((280_000, 280_100)):
        n += 1
        src.write(f"chrUn_test\t{1000 + 100 * i}\t{1100 + 100 * i}\tt{n}\n")
        t2t.write(f"chr2\t{st}\t{st + 100}\tt{n}\n")
    src.close(); t2t.close()
    with open(os.path.join(out, "external", "lift", "blacklist.bed"), "w") as fh:
        fh.write("chr2\t200000\t210000\n")

    # ---------------------------------------------------------------- samples
    design = []
    for cell, times, run in (("LineA", (18, 36), "runA"), ("LineB", (24, 48), "runB")):
        for drug in ("Cisplatin", "Taxol"):
            for h in times:
                design.append(dict(sample_id=f"{cell}_{drug}_{h}h_IP", cell_type=cell, drug=drug, hours=str(h),
                                   series_id=f"{cell}_{drug}", control_id=f"{cell}_input", run=run))
    # peaks: 30 shared positions + 10 per drug + 6 per cell line
    # Peaks go on chr3, which the liftover map does not cover: their large IP pile-ups would otherwise sit, by chance,
    # on high or low values of the null track and give it a slope in the external comparison. They are at least
    # 1.5 kb apart, so no two planted peaks merge into one region, and clear of the exclude_bed region.
    taken = []

    def positions(k):
        out_ = []
        while len(out_) < k:
            p = int(RNG.integers(2000, 198_000))
            if 148_000 < p < 154_000 or any(abs(p - q) < 1500 for q in taken):
                continue
            taken.append(p)
            out_.append(("chr3", p))
        return out_
    shared = positions(30)
    by_drug = {d: positions(10) for d in ("Cisplatin", "Taxol")}
    by_cell = {c: positions(6) for c in ("LineA", "LineB")}
    for c, p in shared + sum(by_drug.values(), []) + sum(by_cell.values(), []):
        seqs[c][p - len(MOTIF) // 2:p - len(MOTIF) // 2 + len(MOTIF)] = list(MOTIF)
    # rewrite the FASTA with the planted motifs
    with open(fa, "w") as fh:
        for fa_name, canon, L in CHROMS + [MITO]:
            fh.write(f">{fa_name} Synthetic organism chromosome {canon[3:]}\n")
            s = "".join(seqs[canon])
            for i in range(0, L, 80):
                fh.write(s[i:i + 80] + "\n")
    sh("samtools", "faidx", fa)

    def write_bam(path, rate_fn, n_frag, mapq_sat=0):
        """Paired-end fragments drawn from rate_fn(chrom) -> per-base weights (canonical names)."""
        sam = path[:-4] + ".sam"
        with open(sam, "w") as fh:
            fh.write("@HD\tVN:1.6\tSO:unsorted\n")
            for fa_name, canon, L in CHROMS + [MITO]:
                fh.write(f"@SQ\tSN:{fa_name}\tLN:{L}\n")
            w_all = {canon: rate_fn(canon) for _, canon, _ in CHROMS}
            tot = np.array([w_all[c].sum() for _, c, _ in CHROMS])
            per = RNG.multinomial(n_frag, tot / tot.sum())
            k = 0
            for (fa_name, canon, L), m in zip(CHROMS, per):
                w = w_all[canon] / w_all[canon].sum()
                starts = RNG.choice(L - 400, size=m, p=w[: L - 400] / w[: L - 400].sum())
                flen = RNG.integers(150, 260, size=m)
                s = "".join(seqs[canon])
                for st, fl in zip(starts, flen):
                    k += 1
                    st = int(st); fl = int(fl)
                    in_sat = canon == SAT[0] and SAT[1] <= st < SAT[2]
                    mq = mapq_sat if in_sat else 42
                    r1 = s[st:st + READ]; r2 = s[st + fl - READ:st + fl]
                    q = "I" * READ
                    fh.write(f"f{k}\t99\t{fa_name}\t{st + 1}\t{mq}\t{READ}M\t=\t{st + fl - READ + 1}\t{fl}\t{r1}\t{q}\n")
                    fh.write(f"f{k}\t147\t{fa_name}\t{st + fl - READ + 1}\t{mq}\t{READ}M\t=\t{st + 1}\t{-fl}\t{r2}\t{q}\n")
        sh("samtools", "sort", "-o", path, sam)
        sh("samtools", "index", path)
        os.remove(sam)

    def input_rate(canon):
        L = dict((c2, L2) for _, c2, L2 in CHROMS)[canon]
        return np.ones(L)

    expected = {"effect_dmg_real_log2_per_sd": EFFECT, "samples": []}
    for cell, run in (("LineA", "runA"), ("LineB", "runB")):
        write_bam(os.path.join(out, "results", run, f"{cell}_input.mLb.clN.sorted.bam"), input_rate, 60_000)
    # a second, DIFFERENT input BAM under the same file name in a second run folder, as nf-core leaves it: every run
    # processes the cell line's input again, and the copies differ. The LineA Taxol IPs are paired with this one.
    write_bam(os.path.join(out, "results", "runA2", "LineA_input.mLb.clN.sorted.bam"), input_rate, 50_000)
    rows = []
    for i, d in enumerate(design):
        pk = shared + by_drug[d["drug"]] + by_cell[d["cell_type"]]

        def ip_rate(canon, pk=pk):
            L = dict((c2, L2) for _, c2, L2 in CHROMS)[canon]
            z = (fields[("dmg_real", canon)] - mu) / sd
            r = 2.0 ** (EFFECT * z)
            for c, p in pk:
                if c == canon:
                    r[max(0, p - 400):p + 400] += 25.0
            return r
        run = d["run"] if not (d["cell_type"] == "LineA" and d["drug"] == "Taxol") else "runA2"
        bam = os.path.join(out, "results", run, f"{d['sample_id']}.mLb.clN.sorted.bam")
        write_bam(bam, ip_rate, 60_000)
        peaks = os.path.join(out, "results", run, f"{d['sample_id']}_peaks.narrowPeak")
        with open(peaks, "w") as fh:
            for j, (c, p) in enumerate(sorted(pk)):
                jitter = int(RNG.integers(-30, 30))
                st = p - 250 + jitter
                fh.write(f"{fa_of[c]}\t{st}\t{st + 500}\t{d['sample_id']}_peak_{j + 1}\t100\t.\t"
                         f"{RNG.uniform(3, 12):.2f}\t{RNG.uniform(5, 20):.2f}\t{RNG.uniform(3, 15):.2f}\t{250 - jitter}\n")
        ctl = os.path.join(out, "results", run if d["cell_type"] == "LineB" else run,
                           f"{d['cell_type']}_input.mLb.clN.sorted.bam")
        rows.append({"sample_id": d["sample_id"], "run_id": "fixture01", "results_dir": "",
                     "control_id": d["control_id"], "cell_type": d["cell_type"], "drug": d["drug"],
                     "hours": d["hours"], "series_id": d["series_id"], "cgas_construct": "Flag-cGAS",
                     "genome_build": "SYN1", "aligner": "bowtie2", "peak_type": "narrow_peak",
                     "bam_file": bam, "control_bam": ctl, "peaks_file": peaks, "xstreme_dir": "",
                     "pipeline_id": d["sample_id"]})
        expected["samples"].append(d["sample_id"])
    cols = list(rows[0].keys())
    # explicit paths; tests/run_pipeline_test.sh turns it into the pipeline's sample sheet with
    # setup/resolve_samplesheet.py, which adds the library names
    with open(os.path.join(out, "manifest.tsv"), "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(r[c] for c in cols) + "\n")

    # ---------------------------------------------------------------- config (crossrun style)
    here = os.path.dirname(os.path.abspath(__file__))
    import yaml
    with open(os.path.join(here, "..", "conf", "config_damage.yaml")) as fh:
        cfg = yaml.safe_load(fh)
    r = lambda p: os.path.join(out, "ref", p)       # noqa: E731
    cfg.update({
        "manifest": None, "outdir": os.path.join(out, "unused_outdir"), "threads": 2,
        "genome_build": "SYN1", "genome_fasta": r("genome.fna"), "chrom_sizes": r("genome.fna.sizes"),
        "chrom_alias": [r("chromAlias.txt")], "exclude_bed": r("rdna.bed"), "repeatmasker": r("rmsk.bed"),
        "censat": r("censat.bed"), "known_motif_dbs": [r("known.meme")], "tf_class_table": None,
        "repeat_consensus_fasta": None,
    })
    cfg["qc"].update({"mappability_k": 50, "mappability_bedgraph": None})
    cfg["bins"].update({"size": 200, "tuning_record": None, "unique_mapq": 30})
    cfg["binding_models"].update({"min_bins_per_class": 200, "level1_mode": "inline"})
    cfg["motifs"].update({"min_width": 8, "xstreme_maxw": 16, "meme_nmotifs": 2, "summit_flank": 50,
                          "meme_extra_args": "-mod zoops -evt 1"})
    cfg["extra_plots"] = {"enabled": False}
    with open(os.path.join(out, "config.yaml"), "w") as fh:
        yaml.safe_dump(cfg, fh, sort_keys=False)
    with open(os.path.join(out, "expected.json"), "w") as fh:
        json.dump(expected, fh, indent=1)
    shutil.rmtree(os.path.join(out, "tmp"))
    print(f"fixture in {out}: {len(rows)} IP samples")


if __name__ == "__main__":
    main()
