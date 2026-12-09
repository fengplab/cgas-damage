#!/usr/bin/env python3
"""Build the crossrun manifest for the cGAS DNA-damage analysis from the project sample sheet.

    python3 setup/make_manifest.py --sheet sample_metadata.xlsx \
        --results-root '<nf-core results root>' --out manifest_damage.tsv

Normally called by setup/make_samplesheet.sh (pixi run -e setup samplesheet ...), which logs the run.

The sheet has one row per library, inputs included; the crossrun manifest has one row per IP with its input named in
control_id, so the input rows are turned into control_id values and dropped. Nothing about storage is built in:
--results-dir is the nf-core --outdir for a sample: the directory holding <aligner>/merged_library/macs3/.
Write {sample_id} in it when each sample was its own nf-core run with its own --outdir, which is the layout
this project uses -- results/<sample>/bowtie2/merged_library/... -- and each row gets its own path. Without
the placeholder the same directory goes into every row, for a single run that produced all the samples. The laptop path (/Volumes/...) and the cluster NFS path are not assumed to
correspond -- give the path as the cluster sees it, because that is where the pipeline reads it.

Columns written, and what each is for:
    sample_id run_id results_dir        required by crossrun step 0
    control_id                          the input library for this IP (from "Corresponding Input Sample ID")
    cell_type drug                      the categorical covariates of the damage models
    hours                               numeric time within a series (time_var); blank when the sheet has no
                                        duration (e.g. Mock), never 0 -- a made-up 0 h would enter the models
                                        as a real time point
    series_id                           one time course = cell line x drug; blank for a stand-alone sample
    cgas_construct fraction antibody    recorded, constant here, so not model terms
    drug_class dose_um                  recorded; dose is a function of drug in this design, so not a model term
    genome_build aligner peak_type      checked by step 0 against the run

A row whose IP names an input that is not in the sheet, or whose genome build differs from the others, is an error.
"""
import argparse
import csv
import glob
import os
import re
import sys

COLS = ["sample_id", "run_id", "results_dir", "control_id", "cell_type", "drug", "hours", "series_id",
        "cgas_construct", "fraction", "antibody", "drug_class", "dose_um", "genome_build", "aligner", "peak_type"]


def read_sheet(path):
    if path.lower().endswith((".tsv", ".txt")):
        with open(path, newline="") as fh:
            return [dict(r) for r in csv.DictReader(fh, delimiter="\t")]
    try:
        import openpyxl
    except ImportError:
        sys.exit("reading .xlsx needs openpyxl (pip install openpyxl), or export the sheet as TSV and pass that")
    wb = openpyxl.load_workbook(path, data_only=True)
    ws = wb[wb.sheetnames[0]]
    rows = list(ws.iter_rows(values_only=True))
    head = ["" if c is None else str(c).strip() for c in rows[0]]
    out = []
    for r in rows[1:]:
        if all(c is None or str(c).strip() == "" for c in r):
            continue
        out.append({head[i]: ("" if c is None else str(c).strip()) for i, c in enumerate(r) if i < len(head)})
    return out


def find_results_dirs(root, sample_ids):
    """Map each sample_id to the nf-core --outdir whose macs3 output holds its peak file.

    crossrun names a sample's peaks <sample_id>_peaks.<narrowPeak|broadPeak> (or with _REP<n>) inside
    <outdir>/<aligner>/merged_library/macs3/<peak_type>/. Searching for that file finds the right outdir
    whatever the runs were grouped by -- one per sample, one per drug, one for everything -- instead of
    guessing a directory name from the sample name.
    """
    peak_dirs = []
    for depth in (1, 2, 3):
        peak_dirs += glob.glob(os.path.join(root, *(["*"] * depth), "*", "merged_library", "macs3", "*_peak"))
    peak_dirs = sorted(set(peak_dirs))
    if not peak_dirs:
        sys.exit("no <aligner>/merged_library/macs3/<peak_type> directory anywhere under %s\n"
                 "Is that the directory holding the nf-core run(s)?" % root)
    out, ambiguous = {}, {}
    for sid in sample_ids:
        hits = set()
        for pd in peak_dirs:
            for pat in ("%s_peaks.*Peak" % glob.escape(sid), "%s_REP[0-9]*_peaks.*Peak" % glob.escape(sid)):
                if glob.glob(os.path.join(pd, pat)):
                    # <res>/<aligner>/merged_library/macs3/<peak_type>  ->  <res>
                    hits.add(os.path.abspath(os.path.join(pd, *([os.pardir] * 4))))
        if len(hits) == 1:
            out[sid] = hits.pop()
        elif len(hits) > 1:
            ambiguous[sid] = sorted(hits)
    if ambiguous:
        msg = ["these samples' peaks appear under more than one run directory, so the manifest would be "
               "ambiguous:"]
        for sid, hs in list(ambiguous.items())[:5]:
            msg.append("  %s" % sid)
            msg += ["      %s" % h for h in hs]
        msg.append("")
        msg.append("Give --results-dir explicitly for these, or remove the duplicate runs.")
        sys.exit("\n".join(msg))
    print("searched %s: %d run director%s, %d of %d samples located"
          % (root, len({os.path.abspath(os.path.join(pd, *([os.pardir] * 4))) for pd in peak_dirs}),
             "y" if len(peak_dirs) == 1 else "ies", len(out), len(sample_ids)))
    return out


def slug(x):
    return re.sub(r"[^A-Za-z0-9]+", "", x)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--sheet", required=True, help="the project sample sheet (.xlsx, or a TSV export of it)")
    g = p.add_mutually_exclusive_group(required=True)
    g.add_argument("--results-dir",
                   help="the nf-core --outdir for a sample, as the cluster sees it; may contain {sample_id}, "
                        "which is replaced per row when every sample had its own run")
    g.add_argument("--results-root",
                   help="search this directory for each sample's own peak file and use whichever run "
                        "directory holds it. Use this when you do not know how the nf-core runs were "
                        "grouped -- one run per sample, per drug, or anything else")
    p.add_argument("--genome-build", default=None,
                   help="build name for the manifest's genome_build column; by default it is read out of the sheet's "
                        "Reference Assembly (e.g. GCF_009914755.1_T2T-CHM13v2.0_genomic.fna -> T2T-CHM13v2.0)")
    p.add_argument("--run-id", default="damage01", help="batch label written to run_id (default: damage01)")
    p.add_argument("--out", required=True)
    p.add_argument("--allow-missing-results", action="store_true",
                   help="write the manifest even if --results-dir does not exist (for a dry run elsewhere)")
    a = p.parse_args()

    per_sample = bool(a.results_root) or "{sample_id}" in a.results_dir
    if not per_sample and not os.path.isdir(a.results_dir) and not a.allow_missing_results:
        sys.exit("--results-dir does not exist: %s\n(pass --allow-missing-results to write a manifest anyway; "
                 "crossrun step 0 will refuse it until the path is right)" % a.results_dir)

    rows = read_sheet(a.sheet)
    if not rows:
        sys.exit("the sheet has no data rows")
    need = ["Sample ID", "Library Role", "Cell Type / Lineage", "Corresponding Input Sample ID"]
    miss = [c for c in need if c not in rows[0]]
    if miss:
        sys.exit("the sheet lacks column(s): %s\nfound: %s" % (", ".join(miss), ", ".join(rows[0])))

    inputs = {r["Sample ID"] for r in rows if r.get("Library Role", "").lower() == "input"}
    ips = [r for r in rows if r.get("Library Role", "").lower() != "input"]
    if not ips:
        sys.exit("no IP rows in the sheet (every row has Library Role 'input')")

    resolved_dir = {}
    if a.results_root:
        resolved_dir = find_results_dirs(a.results_root, [r["Sample ID"] for r in ips])

    builds = {r.get("Reference Assembly", "").strip() for r in ips if r.get("Reference Assembly", "").strip()}
    if len(builds) > 1:
        sys.exit("the sheet mixes reference assemblies %s; one analysis is one build" % sorted(builds))
    # crossrun compares the manifest's genome_build with the config's, so it must be the build NAME, not the FASTA
    # file name the sheet records.
    build = a.genome_build
    if build is None:
        ref = next(iter(builds), "")
        m = re.search(r"(T2T-CHM13v[0-9.]+?)(?:_genomic)?(?:\.fn?a)?$", ref) or re.search(r"(T2T-CHM13v[0-9]+\.[0-9]+)", ref)
        if not m:
            sys.exit("cannot read a build name out of Reference Assembly '%s'; pass --genome-build" % ref)
        build = m.group(1)

    out = []
    for r in ips:
        sid = r["Sample ID"]
        ctl = r.get("Corresponding Input Sample ID", "").strip()
        if ctl not in inputs:
            sys.exit("%s: its input '%s' is not an input row in the sheet" % (sid, ctl))
        drug = r.get("Agent", "").strip() or "none"
        hours = r.get("Duration (h)", "").strip()
        # "NA", "NAh", "-" etc. mean no duration: blank, not 0
        if re.fullmatch(r"(?i)(na|n/a|nan|none|null|-|\.)?\s*h?", hours):
            hours = ""
        else:
            m = re.fullmatch(r"([0-9]+(?:\.[0-9]+)?)\s*h?", hours)
            if not m:
                sys.exit("%s: Duration (h) '%s' is not a number of hours" % (sid, hours))
            hours = m.group(1)
        cell = r.get("Cell Type / Lineage", "").strip()
        # a series is one cell line treated with one drug, sampled at several times; a single time point is not a
        # series and gets a blank, so crossrun does not fit a time trend through one observation
        n_times = sum(1 for x in ips if x.get("Cell Type / Lineage", "").strip() == cell
                      and (x.get("Agent", "").strip() or "none") == drug)
        out.append({
            "sample_id": sid, "run_id": a.run_id,
            "results_dir": (resolved_dir.get(sid, "") if a.results_root
                            else a.results_dir.replace("{sample_id}", sid)), "control_id": ctl,
            "cell_type": cell, "drug": drug, "hours": hours,
            "series_id": "%s_%s" % (slug(cell), slug(drug)) if n_times > 1 else "",
            "cgas_construct": r.get("cGAS Construct", "").strip(),
            "fraction": r.get("Fraction", "").strip(),
            "antibody": r.get("Antibody", "").strip(),
            "drug_class": r.get("Agent Class", "").strip(),
            "dose_um": r.get("MOI (μM)", r.get("MOI (uM)", "")).strip(),
            "genome_build": build,
            "aligner": "bowtie2" if "bowtie2" in r.get("Aligner + Version", "").lower() else "",
            "peak_type": r.get("Peak Caller Mode", "").strip(),
        })

    seen = {}
    for r in out:
        seen.setdefault(r["sample_id"], 0)
        seen[r["sample_id"]] += 1
    dup = [k for k, v in seen.items() if v > 1]
    if dup:
        sys.exit("duplicate sample_id(s) in the sheet: %s" % ", ".join(sorted(dup)))

    # crossrun step 0 needs <results_dir>/<aligner>/merged_library/macs3/<peak_type>; check it here so a wrong
    # --results-dir is a message about the manifest rather than a step-0 failure 20 minutes later
    if not a.allow_missing_results:
        bad = []
        for r in out:
            if not r["results_dir"]:
                bad.append((r["sample_id"], "(no run directory found)"))
                continue
            res, al = r["results_dir"], r["aligner"] or "*"
            pt = r["peak_type"] or "*_peak"
            if not glob.glob(os.path.join(res, al, "merged_library", "macs3", pt)):
                bad.append((r["sample_id"], res))
        if bad:
            msg = ["%d of %d samples have no <aligner>/merged_library/macs3/<peak_type> under their results_dir:"
                   % (len(bad), len(out))]
            for sid, res in bad[:5]:
                msg.append("  %s -> %s" % (sid, res))
            if len(bad) > 5:
                msg.append("  ... and %d more" % (len(bad) - 5))
            msg.append("")
            msg.append("results_dir must be the nf-core --outdir for that sample. If each sample was its own")
            msg.append("run, pass --results-dir '<root>/{sample_id}' so every row gets its own path.")
            msg.append("Pass --allow-missing-results to write the manifest anyway.")
            sys.exit("\n".join(msg))

    with open(a.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=COLS, delimiter="\t", lineterminator="\n", extrasaction="raise")
        w.writeheader()
        w.writerows(out)
    print("wrote %s: %d IP samples, %d input librar%s named in control_id"
          % (a.out, len(out), len({r["control_id"] for r in out}),
             "y" if len({r["control_id"] for r in out}) == 1 else "ies"))
    print("  %-10s %s  (from Reference Assembly '%s')" % ("build", build, next(iter(builds), "")))
    for c in ("cell_type", "drug"):
        vals = sorted({r[c] for r in out})
        print("  %-10s %s" % (c, ", ".join("%s (%d)" % (v, sum(1 for r in out if r[c] == v)) for v in vals)))


if __name__ == "__main__":
    main()
