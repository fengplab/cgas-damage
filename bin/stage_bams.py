#!/usr/bin/env python3
"""Lay out staged BAMs under their library names, so that different BAMs with the same file name (nf-core writes
an input BAM under one name in every run folder) can sit side by side in one task.

Nextflow stages the BAMs and their indexes into numbered folders (bam_in/1/x.bam, bai_in/1/x.bam.bai, ...) in the
order of --names. This links them as <out>/<library>.bam and <out>/<library>.bam.bai.

    stage_bams.py --out bams --names LIB1 LIB2 --bams bam_in/1/a.bam bam_in/2/a.bam --bais bai_in/1/a.bam.bai bai_in/2/a.bam.bai
"""
import argparse
import os
import re
import sys


def die(msg):
    sys.exit(f"[stage_bams] ERROR: {msg}")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", required=True)
    ap.add_argument("--names", nargs="*", default=[])
    ap.add_argument("--bams", nargs="*", default=[])
    ap.add_argument("--bais", nargs="*", default=[])
    a = ap.parse_args()
    if not (len(a.names) == len(a.bams) == len(a.bais)):
        die(f"{len(a.names)} names, {len(a.bams)} BAMs and {len(a.bais)} indexes: they must match one to one")
    if len(set(a.names)) != len(a.names):
        die("library names repeat")
    os.makedirs(a.out, exist_ok=True)
    for n, b, i in zip(a.names, a.bams, a.bais):
        if not re.fullmatch(r"[A-Za-z0-9._-]+", n):
            die(f"library name '{n}' may contain only letters, digits, _ . -")
        if os.path.basename(i) != os.path.basename(b) + ".bai":
            die(f"{i} is not the index of {b} (staging order mismatch)")
        for src, dst in ((b, f"{n}.bam"), (i, f"{n}.bam.bai")):
            if not os.path.exists(src):
                die(f"staged file not found: {src}")
            os.symlink(os.path.realpath(src), os.path.join(a.out, dst))
    print(f"[stage_bams] {len(a.names)} libraries in {a.out}/", file=sys.stderr)


if __name__ == "__main__":
    main()
