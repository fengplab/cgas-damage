#!/usr/bin/env python3
"""Per-task configuration for a Nextflow process that runs crossrun scripts.

Nextflow stages every input into the task directory, so the paths in the user's config (as the cluster sees them)
are not the ones a task should read. This writes a copy of the config in which
  - outdir is the task directory, so work/, tables/ and figures/ are created there;
  - every file setting is the staged copy given with --ref, and every file setting NOT given is cleared, so no task
    reads a file Nextflow did not stage (and caching sees every input);
  - manifest is a copy of the sample sheet whose bam_file / control_bam / peaks_file point to the staged copies
    found in the --staged directories (by file name), left as they are otherwise. With --staged-libs DIR, bam_file
    and control_bam point to DIR/<bam_library>.bam and DIR/<control_library>.bam instead (bin/stage_bams.py), and
    every library the sheet names must be there: BAMs are matched by library, never by file name, because
    different BAMs can share a file name;
  - --set overrides any other value (YAML syntax, dotted keys: bins.size=200).

    task_config.py --config CFG --samplesheet SS [--ref KEY=PATH ...] [--staged DIR ...] [--staged-libs DIR]
                   [--set KEY=VALUE ...]
                   --out-config task_config.yaml --out-samplesheet task_samples.tsv

List settings (chrom_alias, known_motif_dbs) take --ref once per file.
"""
import argparse
import csv
import os
import sys

import yaml

# every setting that names a file or directory; lists are marked
FILE_KEYS = {
    "genome_fasta": False, "chrom_sizes": False, "chrom_alias": True, "include_bed": False, "exclude_bed": False,
    "repeatmasker": False, "censat": False, "genes_bed": False, "known_motif_dbs": True, "tf_class_table": False,
    "repeat_consensus_fasta": False, "qc.mappability_bedgraph": False, "qc.genmap_index": False,
    "bins.mappability_bedgraph": False, "bins.tuning_record": False, "contigs.viral_fasta": False,
    "extra_plots.coverage_bands": False, "regions.input_peaks_dir": False,
}
STAGED_COLS = ("bam_file", "control_bam", "peaks_file", "xstreme_dir")


def die(msg):
    sys.exit(f"[task_config] ERROR: {msg}")


def set_key(cfg, dotted, value):
    parts = dotted.split(".")
    d = cfg
    for p in parts[:-1]:
        if not isinstance(d.get(p), dict):
            d[p] = {}
        d = d[p]
    d[parts[-1]] = value


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--config", required=True)
    ap.add_argument("--samplesheet", required=True)
    ap.add_argument("--ref", action="append", default=[], metavar="KEY=PATH")
    ap.add_argument("--staged", action="append", default=[], metavar="DIR")
    ap.add_argument("--staged-libs", metavar="DIR")
    ap.add_argument("--set", action="append", default=[], metavar="KEY=VALUE")
    ap.add_argument("--out-config", required=True)
    ap.add_argument("--out-samplesheet", required=True)
    a = ap.parse_args()

    with open(a.config) as fh:
        cfg = yaml.safe_load(fh) or {}

    # clear every file setting, then fill in the staged ones
    for k, is_list in FILE_KEYS.items():
        set_key(cfg, k, [] if is_list else None)
    for r in a.ref:
        if "=" not in r:
            die(f"--ref takes KEY=PATH, got {r}")
        k, v = r.split("=", 1)
        if k not in FILE_KEYS:
            die(f"--ref {k}: not a file setting ({', '.join(sorted(FILE_KEYS))})")
        if not os.path.exists(v):
            die(f"--ref {k}: staged file not found: {v}")
        v = os.path.abspath(v)
        if FILE_KEYS[k]:
            parts = k.split(".")
            cur = cfg
            for p in parts[:-1]:
                cur = cur[p]
            cur[parts[-1]].append(v)
        else:
            set_key(cfg, k, v)
    # the extra figures belong to the removed virus report, and the Level 1 Slurm array belongs to the removed motif
    # models (00_setup.py would otherwise announce a Slurm submission that never happens)
    set_key(cfg, "extra_plots.enabled", False)
    set_key(cfg, "binding_models.level1_mode", "inline")
    for kv in a.set:
        if "=" not in kv:
            die(f"--set takes KEY=VALUE, got {kv}")
        k, v = kv.split("=", 1)
        set_key(cfg, k, yaml.safe_load(v))
    cfg["outdir"] = os.path.abspath(".")
    cfg["manifest"] = os.path.abspath(a.out_samplesheet)

    # staged files by name
    staged = {}
    for d in a.staged:
        if not os.path.isdir(d):
            die(f"--staged {d}: not a directory")
        for n in os.listdir(d):
            staged.setdefault(n, os.path.abspath(os.path.join(d, n)))
    with open(a.samplesheet, newline="", encoding="utf-8-sig") as fh:
        rd = csv.DictReader(fh, delimiter="\t")
        cols = rd.fieldnames
        rows = list(rd)
    if not rows:
        die(f"{a.samplesheet} has no rows")
    n_staged = 0
    if a.staged_libs:
        for c in ("bam_library", "control_library"):
            if c not in cols:
                die(f"{a.samplesheet} has no {c} column (rebuild it with setup/make_samplesheet.sh)")
        missing = []
        for r in rows:
            for col, lib in (("bam_file", "bam_library"), ("control_bam", "control_library")):
                if not r.get(lib):
                    continue
                f = os.path.join(a.staged_libs, r[lib] + ".bam")
                if not os.path.exists(f):
                    missing.append(f)
                    continue
                r[col] = os.path.abspath(f)
                n_staged += 1
        if missing:
            die("libraries named in the sample sheet but not staged: " + ", ".join(sorted(set(missing))))
    for r in rows:
        for c in STAGED_COLS:
            if a.staged_libs and c in ("bam_file", "control_bam"):
                continue
            v = r.get(c) or ""
            if v and os.path.basename(v.rstrip("/")) in staged:
                r[c] = staged[os.path.basename(v.rstrip("/"))]
                n_staged += 1
    with open(a.out_samplesheet, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    with open(a.out_config, "w") as fh:
        yaml.safe_dump(cfg, fh, sort_keys=False)
    print(f"[task_config] {len(rows)} samples, {n_staged} file paths pointed at staged copies, "
          f"{len(a.ref)} reference file(s)", file=sys.stderr)


if __name__ == "__main__":
    main()
