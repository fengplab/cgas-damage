#!/usr/bin/env python3
"""Turn a crossrun manifest (sample_id, results_dir, control_id, covariates) into the pipeline's sample sheet,
with every file the pipeline stages written out as an explicit path.

    python3 setup/resolve_samplesheet.py --config conf/config_damage.yaml --manifest manifest_damage.tsv \
        --out samplesheet_damage.tsv

The file resolution is crossrun's own (bin/00_setup.py, run on a scratch copy of the config), so the BAM, input
BAM and peak file of each sample are found exactly as the crossrun steps found them. This script then checks that
every one of them, and every BAM index, exists, and writes the sheet. Sample identity is the sample_id column of
the manifest; nothing is inferred from file names.

Output columns: the manifest's own columns (results_dir kept for the record), then
    bam_file  control_bam  peaks_file  xstreme_dir  pipeline_id  bam_library  control_library
xstreme_dir is filled only when the nf-core run has one (needed only for motifs.discovery: pipeline).

Library names. A library is one BAM file, identified by its path. Its name is the file name without .bam and
nf-core's .mLb.clN[.sorted] suffix, as crossrun named it, unless several different files share that name. nf-core
writes the input BAM again in every run folder (one run per cell line x drug here), and those copies are not the
same library: each run aligned and filtered its input on its own, and each IP's peaks were called against its own
run's copy. Same-named files therefore get the folder that tells them apart appended:
    MDAMB231FlagcGASinput_NA_NAh_Input_REP1__MDAMB231FlagcGAS_Cisplatin30uM_IP
and each IP keeps the input from its own run. The log lists every such group.

A BAM index older than its BAM is an error: the BAM was rewritten after it was indexed, and region reads through
a stale index can be silently wrong. Re-index it (samtools index <bam>) or re-run the step that wrote it.

The input may also be a sheet with explicit bam_file / control_bam / peaks_file columns (no results_dir); it is
then checked and given library names the same way.
"""
import argparse
import csv
import os
import re
import shutil
import subprocess
import sys
import tempfile

import yaml

HERE = os.path.dirname(os.path.abspath(__file__))
SETUP_PY = os.path.join(HERE, "..", "bin", "00_setup.py")
ADDED = ["bam_file", "control_bam", "peaks_file", "xstreme_dir", "pipeline_id", "bam_library", "control_library"]
SAFE = re.compile(r"[^A-Za-z0-9._-]+")


def die(msg):
    sys.exit(f"[samplesheet] ERROR: {msg}")


def base_name(path):
    """crossrun's library name: file name without .bam and nf-core's .mLb.clN[.sorted] suffix."""
    n = re.sub(r"\.bam$", "", os.path.basename(path))
    return re.sub(r"\.mLb\.clN(\.sorted)?$", "", n)


def library_names(paths):
    """Name every distinct BAM path. A name shared by several paths gets, appended after '__', the first directory
    below the paths' common parent (the nf-core run folder). Returns {path: name} and the shared groups."""
    paths = sorted(set(paths))
    by_base = {}
    for p in paths:
        by_base.setdefault(base_name(p), []).append(p)
    names, groups = {}, {}
    for b, ps in by_base.items():
        if len(ps) == 1:
            names[ps[0]] = b
            continue
        common = os.path.commonpath([os.path.dirname(p) for p in ps])
        for p in ps:
            rel = os.path.relpath(os.path.dirname(p), common)
            tag = rel.split(os.sep)[0] if rel != "." else ""
            if not tag:
                die(f"cannot tell apart the BAMs named {b}: {ps}")
            names[p] = f"{b}__{SAFE.sub('_', tag)}"
        groups[b] = ps
    if len(set(names.values())) != len(names):
        die("library names are not unique after adding run folders: " +
            ", ".join(sorted(n for n in names.values() if list(names.values()).count(n) > 1)))
    return names, groups


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--config", required=True, help="crossrun-style config (conf/config_damage.yaml)")
    p.add_argument("--manifest", help="manifest to resolve (default: the config's manifest)")
    p.add_argument("--out", required=True)
    a = p.parse_args()

    with open(a.config) as fh:
        cfg = yaml.safe_load(fh)
    manifest = os.path.abspath(a.manifest or cfg.get("manifest") or die("no --manifest and none in the config"))
    if not os.path.exists(manifest):
        die(f"manifest not found: {manifest}")
    with open(manifest, encoding="utf-8-sig") as fh:
        head = fh.readline().rstrip("\r\n").split("\t")
    if "results_dir" not in head and not {"bam_file", "peaks_file"} <= set(head):
        die(f"{manifest} has neither a results_dir column nor bam_file and peaks_file columns")

    tmp = tempfile.mkdtemp(prefix="samplesheet_")
    try:
        c = dict(cfg)
        c["manifest"] = manifest
        c["outdir"] = tmp
        # settings 00_setup.py validates but the sample sheet does not depend on
        c["extra_plots"] = {"enabled": False}
        tcfg = os.path.join(tmp, "config.yaml")
        with open(tcfg, "w") as fh:
            yaml.safe_dump(c, fh, sort_keys=False)
        r = subprocess.run([sys.executable, SETUP_PY, tcfg])
        if r.returncode != 0:
            die("bin/00_setup.py could not resolve the manifest (message above)")
        with open(os.path.join(tmp, "work", "samples.tsv"), newline="") as fh:
            rows = list(csv.DictReader(fh, delimiter="\t"))
        with open(os.path.join(tmp, "work", "missing_files.tsv"), newline="") as fh:
            missing = [m for m in csv.DictReader(fh, delimiter="\t")]
    finally:
        shutil.rmtree(tmp)

    problems = []
    for m in missing:
        if m["file"] in ("bam_file", "control_bam", "peaks_file"):
            problems.append(f"{m['sample_id']}: {m['file']} not found ({m['detail']})")
    for row in rows:
        s = row["sample_id"]
        for k in ("bam_file", "peaks_file"):
            if not row.get(k):
                problems.append(f"{s}: no {k}")
        if (row.get("control_id") or "").strip() and not row.get("control_bam"):
            problems.append(f"{s}: control_id {row['control_id']} has no control_bam")
        for k in ("bam_file", "control_bam"):
            b = row.get(k)
            # the pipeline stages <bam>.bai next to each BAM (nf-core/chipseq writes it that way)
            if b and not os.path.exists(b + ".bai"):
                problems.append(f"{s}: {k} has no index {b}.bai")
            elif b and os.path.getmtime(b + ".bai") < os.path.getmtime(b):
                problems.append(f"{s}: {k} index is older than the BAM (re-index it: samtools index {b}): {b}.bai")
    if problems:
        die("the sample sheet would be incomplete:\n  " + "\n  ".join(sorted(set(problems))))

    names, groups = library_names([r[k] for r in rows for k in ("bam_file", "control_bam") if r.get(k)])
    for r in rows:
        r["bam_library"] = names[r["bam_file"]]
        r["control_library"] = names[r["control_bam"]] if r.get("control_bam") else ""
    for b, ps in sorted(groups.items()):
        print(f"[samplesheet] {len(ps)} different BAMs are named {b}; each is its own library, and each IP keeps its own run's:")
        for p in ps:
            users = sorted(r["sample_id"] for r in rows if p in (r["bam_file"], r.get("control_bam")))
            print(f"    {names[p]}\t{os.path.getsize(p)} bytes\t{p}\tused by {', '.join(users)}")

    cols = [h for h in head if h] + [k for k in ADDED if k not in head]
    tmp_out = a.out + ".tmp"
    with open(tmp_out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", extrasaction="ignore", restval="", lineterminator="\n")
        w.writeheader()
        for row in rows:
            w.writerow(row)
    os.replace(tmp_out, a.out)
    ips = len(rows)
    inputs = len({r["control_bam"] for r in rows if r.get("control_bam")})
    input_names = len({base_name(r["control_bam"]) for r in rows if r.get("control_bam")})
    print(f"[samplesheet] wrote {a.out}: {ips} IP samples; {inputs} input libraries "
          f"({input_names} input names, {len(groups)} of them shared by several BAMs)")


if __name__ == "__main__":
    main()
