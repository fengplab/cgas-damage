// crossrun step 01: chromosome alias table, canonical genome sizes, RepeatMasker / CenSat class BEDs,
// include/exclude BEDs, and every sample's peaks as BED5 (canonical contig names).
// Runs crossrun's own scripts (bin/00_setup.py, bin/steps/01_prepare_inputs.sh) against a per-task config
// (bin/task_config.py) that points at the files Nextflow staged.
process PREPARE_INPUTS {
    tag "${params.run_name}"
    container params.containers['cgas-damage-r']

    // genome.sizes and chrom_alias.tsv are the inputs setup/liftover_confident.sh and the blacklist builders take
    publishDir "${params.publish_dir}/${params.run_name}/inputs", mode: 'copy', pattern: 'published/*',
        saveAs: { fn -> fn.tokenize('/')[-1] }

    input:
    path config
    path samplesheet
    tuple val(ref_args), path(ref_files, stageAs: 'refs/*')
    path peaks, stageAs: 'peaks_in/*'

    output:
    path 'work/annot', emit: annot
    path 'work/peaks', emit: peaks
    path 'published/*', emit: published
    path 'versions.yml', emit: versions

    script:
    """
    BIN="\$(dirname "\$(command -v task_config.py)")"
    task_config.py --config '${config}' --samplesheet '${samplesheet}' ${ref_args} --staged peaks_in \\
        --set threads=${task.cpus} --out-config task_config.yaml --out-samplesheet task_samples.tsv
    00_setup.py task_config.yaml
    bash "\$BIN/steps/01_prepare_inputs.sh" work/config.env
    n=\$(( \$(wc -l < work/peaks/peak_stats.tsv) - 1 ))
    (( n > 0 )) || { echo "no peak set prepared" >&2; exit 1; }
    awk -F'\\t' 'NR > 1 && \$2 == 0 { print "ERROR: " \$1 " has no peaks on genome chromosomes"; bad = 1 } END { exit bad }' work/peaks/peak_stats.tsv
    mkdir published
    cp work/annot/genome.sizes work/annot/chrom_alias.tsv work/annot/chrom_naming_report.tsv work/annot/rename_log.tsv \\
       work/annot/chrom_overlap.tsv work/peaks/peak_stats.tsv work/missing_files.tsv published/

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 -c 'import platform; print(platform.python_version())')
        bedtools: \$(bedtools --version | sed 's/^bedtools v//')
    END_VERSIONS
    """

    stub:
    """
    mkdir -p work/annot work/peaks
    mkdir -p published
    touch work/annot/genome.sizes work/annot/chrom_alias.tsv work/peaks/peak_stats.tsv published/genome.sizes
    printf '"%s":\\n    python: stub\\n' "${task.process}" > versions.yml
    """
}
