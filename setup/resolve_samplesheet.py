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
    bam_file  control_bam  peaks_file  xstreme_dir  pipeline_id
xstreme_dir is filled only when the nf-core run has one (needed only for motifs.discovery: pipeline).
"""
import argparse
import csv
import os
import shutil
import subprocess
import sys
import tempfile

import yaml

HERE = os.path.dirname(os.path.abspath(__file__))
SETUP_PY = os.path.join(HERE, "..", "bin", "00_setup.py")
ADDED = ["bam_file", "control_bam", "peaks_file", "xstreme_dir", "pipeline_id"]


def die(msg):
    sys.exit(f"[samplesheet] ERROR: {msg}")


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
    if "results_dir" not in head:
        die(f"{manifest} has no results_dir column; it is already a sample sheet, or not a crossrun manifest")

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
    if problems:
        die("the sample sheet would be incomplete:\n  " + "\n  ".join(sorted(set(problems))))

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
    print(f"[samplesheet] wrote {a.out}: {ips} IP samples, {inputs} distinct input BAMs")


if __name__ == "__main__":
    main()
