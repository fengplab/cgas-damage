// crossrun step 17: the sample-level design (which covariate levels are estimable, which samples have an IP and
// an input BAM). COMPARE_EXTERNAL fits only the samples in its design matrix.
process DESIGN {
    tag "${params.run_name}"
    container params.containers['cgas-damage-r']

    publishDir "${params.publish_dir}/${params.run_name}/tables", mode: 'copy', pattern: 'tables/*.tsv',
        saveAs: { fn -> fn.tokenize('/')[-1] }

    input:
    path config
    path samplesheet
    tuple val(ref_args), path(ref_files, stageAs: 'refs/*')

    output:
    path 'work/models', emit: models
    path 'tables/design_*.tsv', emit: tables
    path 'versions.yml', emit: versions

    script:
    """
    BIN="\$(dirname "\$(command -v task_config.py)")"
    task_config.py --config '${config}' --samplesheet '${samplesheet}' ${ref_args} \\
        --set threads=${task.cpus} --out-config task_config.yaml --out-samplesheet task_samples.tsv
    00_setup.py task_config.yaml
    Rscript "\$BIN/R/65_design.R" task_config.yaml

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        R: \$(Rscript -e 'cat(as.character(getRversion()))')
        data.table: \$(Rscript -e 'cat(as.character(packageVersion("data.table")))')
    END_VERSIONS
    """

    stub:
    """
    mkdir -p work/models tables && touch tables/design_samples.tsv
    printf '"%s":\\n    R: stub\\n' "${task.process}" > versions.yml
    """
}
