#!/usr/bin/env bash
# Version of a conda package in the active environment (the pixi environment baked into the image), read from its
# conda-meta record. For tools that have no --version flag (the UCSC utilities).
#   conda_pkg_version.sh ucsc-bigwigaverageoverbed   ->  502
set -euo pipefail
p="${1:?package name}"
prefix="${CONDA_PREFIX:-$(dirname "$(dirname "$(command -v python3)")")}"
for f in "$prefix"/conda-meta/"$p"-[0-9]*.json; do
    if [[ -e "$f" ]]; then basename "$f" .json | sed "s/^$p-//; s/-[^-]*\$//"; exit 0; fi
done
echo "not recorded (no $p in $prefix/conda-meta)"
