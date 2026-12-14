#!/usr/bin/env python3
"""Assemble the bin table directory the R steps read (work/bins/w<size>/) from separately built pieces.

BIN_ANNOTATE writes the annotation (manifest.tsv, classes.tsv, arrays.tsv, <chrom>/...), and BIN_SIGNAL writes one
directory per BAM (<library name>/...). The R code (bin_io.R, models_lib.R) expects them side by side in one
directory with a libraries.tsv, as crossrun's step 16 left them. This links every piece into --out (symbolic links:
nothing is copied, nothing upstream is written) and writes libraries.tsv from the sample sheet.

    assemble_bins.py --annot DIR --lib DIR [DIR ...] --samplesheet task_samples.tsv --out work/bins/w200

Each sample's libraries are the sample sheet's bam_library and control_library (setup/make_samplesheet.sh), the
names BIN_SIGNAL wrote them under; they are never re-derived from file names, because different BAMs (nf-core's
per-run copies of an input) can share one. A sample whose IP or input library is missing is an error: silently
modelling fewer samples is not allowed.
"""
import argparse
import csv
import os
import sys


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--annot", required=True)
    ap.add_argument("--lib", nargs="+", action="extend", required=True)
    ap.add_argument("--samplesheet", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    if not os.path.isfile(os.path.join(a.annot, "manifest.tsv")):
        sys.exit(f"[assemble_bins] ERROR: {a.annot} has no manifest.tsv (not a BIN_ANNOTATE output)")
    os.makedirs(a.out, exist_ok=True)
    for n in os.listdir(a.annot):
        os.symlink(os.path.realpath(os.path.join(a.annot, n)), os.path.join(a.out, n))
    libs = {}
    for d in a.lib:
        if not os.path.isfile(os.path.join(d, "library.json")):
            sys.exit(f"[assemble_bins] ERROR: {d} has no library.json (not a BIN_SIGNAL output)")
        n = os.path.basename(d.rstrip("/"))
        if n in libs:
            sys.exit(f"[assemble_bins] ERROR: two library directories named {n}")
        libs[n] = d
        os.symlink(os.path.realpath(d), os.path.join(a.out, n))

    with open(a.samplesheet, newline="") as fh:
        rd = csv.DictReader(fh, delimiter="\t")
        rows = list(rd)
    for c in ("bam_library", "control_library"):
        if c not in (rd.fieldnames or []):
            sys.exit(f"[assemble_bins] ERROR: {a.samplesheet} has no {c} column (rebuild the sheet with setup/make_samplesheet.sh)")
    out, missing = [], []
    for r in rows:
        for col, kind in (("bam_library", "IP"), ("control_library", "control")):
            n = r.get(col) or ""
            if not n:
                continue
            if n not in libs:
                missing.append(f"{r['sample_id']} {kind} {n}")
                continue
            out.append((r["sample_id"], kind, n, os.path.join(os.path.abspath(a.out), n)))
    if missing:
        sys.exit("[assemble_bins] ERROR: no bin signal for: " + "; ".join(missing))
    with open(os.path.join(a.out, "libraries.tsv"), "w") as fh:
        fh.write("sample_id\tlibrary\tname\tdir\n")
        for row in out:
            fh.write("\t".join(row) + "\n")
    print(f"[assemble_bins] {a.out}: annotation + {len(libs)} libraries, {len(out)} sample/library rows",
          file=sys.stderr)


if __name__ == "__main__":
    main()
