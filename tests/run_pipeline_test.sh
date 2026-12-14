#!/usr/bin/env bash
# End-to-end run of the pipeline on the synthetic fixture (tests/make_fixture.py), local executor, no containers.
# Every tool comes from the pixi test environment, so run it as:  pixi run -e test test-pipeline
#   [MOTIFS=false] bash tests/run_pipeline_test.sh [workdir]        (default workdir tests/tmp)
# Checks the planted answers (tests/check_pipeline_outputs.py) after the run.
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
T="${1:-$ROOT/tests/tmp}"
MOTIFS="${MOTIFS:-true}"
mkdir -p "$T"
T="$(cd "$T" && pwd)"
F="$T/fixture"
rm -rf "$F" "$T/publish" "$T/work"
python3 "$ROOT/tests/make_fixture.py" "$F"
# the sample sheet comes from the same resolver users run (setup/make_samplesheet.sh), so library naming is tested
python3 "$ROOT/setup/resolve_samplesheet.py" --config "$F/config.yaml" --manifest "$F/manifest.tsv" --out "$F/samplesheet.tsv" \
    | tee "$T/samplesheet.log"
export NXF_HOME="${NXF_HOME:-$T/nxf_home}"
cd "$ROOT"
nextflow -log "$T/nextflow.log" run main.nf -profile test -work-dir "$T/work" -ansi-log false \
    --config "$F/config.yaml" --samplesheet "$F/samplesheet.tsv" --publish_dir "$T/publish" \
    --containers_tsv "$ROOT/tests/data/containers.tsv" \
    --bigwig_dir "$F/external/bigwig" --tracks "$F/tracks.tsv" \
    --lift_confident_src "$F/external/lift/confident_src.bed" --lift_confident_t2t "$F/external/lift/confident_t2t.bed" \
    --external_blacklists "$F/external/lift/blacklist.bed" --run_motifs "$MOTIFS"
python3 "$ROOT/tests/check_pipeline_outputs.py" --publish "$T/publish/damage01" --fixture "$F" --motifs "$MOTIFS" \
    --work "$T/work"
