#!/usr/bin/env python3
"""Check a pipeline run on the synthetic fixture against what was planted (tests/make_fixture.py).

    python3 tests/check_pipeline_outputs.py --publish <publish_dir>/<run_name> --fixture <fixture dir> --motifs true|false

Exits non-zero with every failed check listed.
"""
import argparse
import csv
import glob
import gzip
import os
import statistics
import sys

FAIL = []


def check(ok, what):
    print(("ok    " if ok else "FAIL  ") + what)
    if not ok:
        FAIL.append(what)


def tsv(path):
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--publish", required=True)
    ap.add_argument("--fixture", required=True)
    ap.add_argument("--motifs", default="true")
    ap.add_argument("--work", help="Nextflow work directory of the run (library checks)")
    a = ap.parse_args()
    P = a.publish
    motifs = a.motifs.lower() == "true"

    # ---- libraries: the two different LineA inputs that share a file name stay two libraries, each IP with its own
    ss = tsv(os.path.join(a.fixture, "samplesheet.tsv"))
    want_ctl = {r["sample_id"]: ("LineA_input__runA2" if r["sample_id"].startswith("LineA_Taxol")
                                 else "LineA_input__runA" if r["sample_id"].startswith("LineA")
                                 else "LineB_input") for r in ss}
    got_ctl = {r["sample_id"]: r["control_library"] for r in ss}
    check(got_ctl == want_ctl, f"sample sheet: each IP paired with its own run's input library ({got_ctl})")
    check(all(r["bam_library"] == r["sample_id"] for r in ss), "sample sheet: IP library names unchanged")
    if a.work:
        libt = glob.glob(os.path.join(a.work, "*", "*", "work", "bins", "w200", "libraries.tsv"))
        check(len(libt) == 1, f"one assembled bin table in the work directory (found {len(libt)})")
        if libt:
            lr = tsv(libt[0])
            names = {r["name"] for r in lr}
            check(len(names) == 11, f"COMPARE_EXTERNAL: 11 libraries (8 IPs + 3 inputs), got {len(names)}")
            pairs = {r["sample_id"]: r["name"] for r in lr if r["library"] == "control"}
            check(pairs == want_ctl, "COMPARE_EXTERNAL: each sample modelled against its own run's input")
        cp = [os.path.dirname(f) for f in glob.glob(os.path.join(a.work, "*", "*", ".command.sh"))
              if "compare_peaks.R" in open(f).read()]
        if cp:
            staged = sorted(os.path.basename(f) for f in glob.glob(os.path.join(cp[0], "bams", "*.bam")))
            check(len(staged) == 11 and "LineA_input__runA2.bam" in staged and "LineA_input__runA.bam" in staged,
                  f"COMPARE_PEAKS: 11 BAMs staged under library names ({len(staged)})")

    # ---- inputs: canonical names, chrM excluded
    sizes = [l.split("\t")[0] for l in open(os.path.join(P, "inputs", "genome.sizes")).read().split("\n") if l]
    check(sorted(sizes) == ["chr1", "chr2", "chr3"], f"genome.sizes holds chr1-chr3 only (got {sizes})")
    ps = tsv(os.path.join(P, "inputs", "peak_stats.tsv"))
    check(len(ps) == 8 and all(int(r["n_peaks"]) == 46 for r in ps), "8 peak sets of 46 peaks each")

    # ---- design: every IP has an IP and an input BAM
    ds = tsv(os.path.join(P, "tables", "design_samples.tsv"))
    check(len(ds) == 8 and all(r["included"] == "TRUE" for r in ds), "design: all 8 samples included")

    # ---- external tracks on bins: NA where the map cannot reach, never 0
    eb = tsv(os.path.join(P, "external", "external_bins.tsv"))
    by = {(r["chrom"], int(r["bin"])): r for r in eb}
    chr3 = [r for r in eb if r["chrom"] == "chr3"]
    check(len(chr3) == 1000 and all(r["dmg_real"] == "NA" for r in chr3), "chr3 (not in the liftover map): every bin NA")
    sat = [by[("chr1", b)] for b in range(500, 700)]
    check(all(r["dmg_real"] == "NA" for r in sat), "chr1 satellite array (not in the map): every bin NA")
    bl = [by[("chr2", b)] for b in range(1000, 1050)]
    check(all(r["dmg_real"] == "NA" for r in bl), "chr2 200-210 kb (blacklisted): every bin NA")
    check(by[("chr2", 1400)]["dmg_real"] == "NA", "chr2 bin 1400 (only tiles from a contig the bigWigs lack): NA, not 0")
    ok_bins = [r for r in eb if r["dmg_real"] != "NA"]
    check(len(ok_bins) == 2749, f"2749 bins carry track values (got {len(ok_bins)})")
    ts = {r["track"]: r for r in tsv(os.path.join(P, "external", "tracks_summary.tsv"))}
    check(ts["dmg_real"]["tiles_na_absent_contig"] == "2", "tracks_summary: 2 tiles on a contig absent from the bigWigs")
    bs = tsv(os.path.join(P, "external", "blacklist_summary.tsv"))
    check(len(bs) == 1 and bs[0]["tiles_dropped"] == "100", "blacklist_summary: 100 tiles dropped")

    # ---- the comparison recovers the planted association and not the null one
    sd = {t: statistics.stdev(float(r[t]) for r in ok_bins) for t in ("dmg_real", "dmg_null")}
    ov = tsv(os.path.join(P, "tables", "ext_overall.tsv"))
    for arm in ("all", "uniq"):
        real = next(r for r in ov if r["arm"] == arm and r["model"] == "within_class" and r["track"] == "dmg_real")
        null = next(r for r in ov if r["arm"] == arm and r["model"] == "within_class" and r["track"] == "dmg_null")
        r_sd = float(real["estimate"]) * sd["dmg_real"]
        n_sd = float(null["estimate"]) * sd["dmg_null"]
        print(f"      {arm}: dmg_real {r_sd:.3f} log2 per SD (CI {real['ci_low']}..{real['ci_high']} per unit), "
              f"dmg_null {n_sd:.3f} per SD; k = {real['k']}")
        check(real["k"] == "8", f"{arm}: all 8 samples pooled")
        check(float(real["ci_low"]) > 0, f"{arm}: dmg_real effect positive, CI excludes 0")
        check(abs(n_sd) < 0.25 * r_sd, f"{arm}: dmg_null effect under a quarter of dmg_real's (per SD)")
    info = tsv(os.path.join(P, "tables", "ext_level1_info.tsv"))
    check(all(int(r["bins_with_external"]) == 2749 for r in info), "every fit restricted to the 2749 bins with data")

    # ---- peak comparisons: planted drug-specific peaks recovered
    cmp_used = tsv(os.path.join(P, "damage_peaks", "comparisons_used.tsv"))
    check(len({r["comparison"] for r in cmp_used}) == 8, "8 comparisons built from the sample sheet")
    gr = tsv(os.path.join(P, "damage_peaks", "groups.tsv"))
    for line in ("LineA", "LineB"):
        for drug in ("Cisplatin", "Taxol"):
            g = next(r for r in gr if r["comparison"] == f"{line}__drugs" and r["peak_set"] == "all" and r["group"] == drug)
            check(int(g["n_specific"]) == 10, f"{line} {drug}: 10 drug-specific peaks (got {g['n_specific']})")
    check(os.path.exists(os.path.join(P, "damage_peaks", "signal_correlation.tsv")), "signal correlation written")

    # ---- motifs
    mp = os.path.join(P, "damage_peaks", "motif_prevalence.tsv")
    if motifs:
        check(os.path.exists(mp), "motif_prevalence.tsv written")
        if os.path.exists(mp):
            m = [r for r in tsv(mp) if r["peak_set"] == "all" and r["category"] == "all of the group's regions"]
            best = {}
            for r in m:
                k = (r["comparison"], r["group"])
                best[k] = max(best.get(k, 0.0), float(r["pct"]))
            check(best and min(best.values()) >= 80,
                  f"the planted motif's family is in >= 80% of every group's peaks (lowest group best {min(best.values()) if best else 'NA'}%)")
        check(os.path.exists(os.path.join(P, "motifs", "families.tsv")), "motif families published")
    else:
        check(not os.path.exists(mp), "no motif table without the motif steps")

    # ---- versions
    v = open(os.path.join(P, "pipeline_info", "software_versions.yml")).read()
    want = ["PREPARE_INPUTS", "GENMAP_INDEX", "GENMAP_MAP", "MAPPABILITY", "DESIGN", "BIN_ANNOTATE", "BIN_SIGNAL",
            "TRACKS_TO_BINS", "COMPARE_EXTERNAL", "COMPARE_PEAKS"] + (["MOTIF_DISCOVERY", "MOTIF_SCAN"] if motifs else [])
    miss = [w for w in want if f'"{w}":' not in v]
    check(not miss, f"software_versions.yml covers every process (missing: {miss})")

    if FAIL:
        sys.exit(f"{len(FAIL)} check(s) failed")
    print("all checks passed")


if __name__ == "__main__":
    main()
