// cGAS binding (log2 IP/input per bin) regressed on each external track within repeat-class x GC x mappability
// strata, per sample and read version; pooled by REML meta-analysis and shrunk (bin/R/compare_external.R).
process COMPARE_EXTERNAL {
    tag "${params.run_name}"
    container params.containers['cgas-damage-r']

    publishDir "${params.publish_dir}/${params.run_name}", mode: 'copy', pattern: '{tables,figures}/ext*'

    input:
    path config
    path samplesheet
    tuple val(ref_args), path(ref_files, stageAs: 'refs/*')
    path annot, stageAs: 'in/annot'
    path models, stageAs: 'in/models'
    path bin_annot, stageAs: 'in/bin_annot'
    path libs, stageAs: 'libs/*'
    path external_bins
    val bin_size

    output:
    path 'tables/ext_*.tsv', emit: tables
    path 'figures/ext*', emit: figures
    path 'versions.yml', emit: versions

    script:
    """
    BIN="\$(dirname "\$(command -v task_config.py)")"
    task_config.py --config '${config}' --samplesheet '${samplesheet}' ${ref_args} \\
        --set threads=${task.cpus} --set bins.size=${bin_size} --set binding_models.level1_threads=${task.cpus} \\
        --out-config task_config.yaml --out-samplesheet task_samples.tsv
    00_setup.py task_config.yaml
    stage_work.sh --link in/annot work/annot
    stage_work.sh --copy in/models work/models
    assemble_bins.py --annot in/bin_annot --lib libs/* --samplesheet work/samples.tsv --out work/bins/w${bin_size}
    Rscript "\$BIN/R/compare_external.R" task_config.yaml --external '${external_bins}' --out-prefix ext

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        R: \$(Rscript -e 'cat(as.character(getRversion()))')
        fixest: \$(Rscript -e 'cat(as.character(packageVersion("fixest")))')
        metafor: \$(Rscript -e 'cat(as.character(packageVersion("metafor")))')
        ashr: \$(Rscript -e 'cat(as.character(packageVersion("ashr")))')
    END_VERSIONS
    """

    stub:
    """
    mkdir -p tables figures && touch tables/ext_overall.tsv figures/ext01_effects.pdf
    printf '"%s":\\n    R: stub\\n' "${task.process}" > versions.yml
    """
}
