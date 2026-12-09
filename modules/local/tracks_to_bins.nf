// External damage / repair tracks (GSE82213 bigWigs, hg19) on the T2T bins, through the confident per-tile liftover
// map made once by setup/liftover_confident.sh. Bins with no confident tile are NA, not 0 (bin/tracks_to_bins.sh).
process TRACKS_TO_BINS {
    tag "w${bin_size}"
    container params.containers['cgas-damage-r']

    publishDir "${params.publish_dir}/${params.run_name}/external", mode: 'copy', pattern: '*.tsv'

    input:
    path annot, stageAs: 'in/annot'
    path lift_src
    path lift_t2t
    path blacklists, stageAs: 'blacklists/*'
    path tracks
    path bigwigs, stageAs: 'bigwig/*'
    val bin_size

    output:
    path 'external_bins.tsv', emit: bins
    path '*_summary.tsv', emit: summaries
    path 'versions.yml', emit: versions

    script:
    def bl = (blacklists instanceof List ? blacklists : [blacklists]).findAll { f -> f }.collect { f -> "--blacklist '${f}'" }.join(' ')
    """
    tracks_to_bins.sh --sizes in/annot/genome.sizes --bin-size ${bin_size} --lift-src '${lift_src}' --lift-t2t '${lift_t2t}' \\
        ${bl} --tracks '${tracks}' --bigwig-dir bigwig --outdir .

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bedtools: \$(bedtools --version | sed 's/^bedtools v//')
        ucsc-bigwigaverageoverbed: \$(conda_pkg_version.sh ucsc-bigwigaverageoverbed)
        ucsc-bigwiginfo: \$(conda_pkg_version.sh ucsc-bigwiginfo)
    END_VERSIONS
    """

    stub:
    """
    printf 'chrom\\tbin\\tconfident_frac\\n' > external_bins.tsv
    touch tracks_summary.tsv blacklist_summary.tsv
    printf '"%s":\\n    bedtools: stub\\n' "${task.process}" > versions.yml
    """
}
