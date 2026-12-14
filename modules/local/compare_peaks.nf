// Peak comparisons between the damage samples: overlap, group-specific peaks, CenSat context, input-normalised
// signal, and (when the motif steps ran) motif-family prevalence per group (bin/R/compare_peaks.R). Descriptive:
// one replicate per condition.
process COMPARE_PEAKS {
    tag "${params.run_name}"
    container params.containers['cgas-damage-r']

    publishDir "${params.publish_dir}/${params.run_name}", mode: 'copy', pattern: 'damage_peaks'

    input:
    path config
    path samplesheet
    tuple val(ref_args), path(ref_files, stageAs: 'refs/*')
    path annot, stageAs: 'in/annot'
    path peaks, stageAs: 'in/peaks'
    // every library's BAM and index, in one order (empty lists with params.peaks_signal = false); staged into
    // numbered folders because different libraries can share a file name, then linked as bams/<library>.bam
    tuple val(bam_names), path(bam_bams, stageAs: 'bam_in/?/*'), path(bam_bais, stageAs: 'bai_in/?/*')
    path scan, stageAs: 'in/scan'      // motif scans (MOTIF_SCAN); empty list when the motif steps did not run
    path comparisons                   // optional comparisons TSV; empty list = built from the sample sheet

    output:
    path 'damage_peaks', emit: dir
    path 'versions.yml', emit: versions

    script:
    def opts = []
    if (comparisons) { opts << "--comparisons '${comparisons}'" }
    if (!params.peaks_signal) { opts << '--no-signal' }
    def staged = bam_names ? '--staged-libs bams' : ''
    def stage_bams = bam_names ? "stage_bams.py --out bams --names ${bam_names.join(' ')} --bams ${bam_bams} --bais ${bam_bais}" : ''
    """
    BIN="\$(dirname "\$(command -v task_config.py)")"
    ${stage_bams}
    task_config.py --config '${config}' --samplesheet '${samplesheet}' ${ref_args} ${staged} \\
        --set threads=${task.cpus} --out-config task_config.yaml --out-samplesheet task_samples.tsv
    00_setup.py task_config.yaml
    stage_work.sh --link in/annot work/annot
    stage_work.sh --copy in/peaks work/peaks
    if [[ -d in/scan ]]; then stage_work.sh --link in/scan work/scan; fi
    Rscript "\$BIN/R/compare_peaks.R" task_config.yaml --threads ${task.cpus} ${opts.join(' ')}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        R: \$(Rscript -e 'cat(as.character(getRversion()))')
        UpSetR: \$(Rscript -e 'cat(as.character(packageVersion("UpSetR")))')
        pheatmap: \$(Rscript -e 'cat(as.character(packageVersion("pheatmap")))')
        samtools: \$(samtools --version | head -n 1 | sed 's/^samtools //')
    END_VERSIONS
    """

    stub:
    """
    mkdir -p damage_peaks && touch damage_peaks/groups.tsv
    printf '"%s":\\n    R: stub\\n' "${task.process}" > versions.yml
    """
}
