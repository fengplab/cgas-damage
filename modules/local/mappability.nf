// crossrun step 14 (mappability only): per-base single-copy k-mer mappability track, which the bin table
// stratifies on, from GenMap's bedGraph (GENMAP_MAP) or from qc.mappability_bedgraph in the config.
process MAPPABILITY {
    tag "${params.run_name}"
    container params.containers['cgas-damage-r']

    publishDir "${params.publish_dir}/${params.run_name}/qc", mode: 'copy', pattern: 'work/qc/censat_mappability_hist.tsv',
        saveAs: { fn -> fn.tokenize('/')[-1] }

    input:
    path config
    path samplesheet
    tuple val(ref_args), path(ref_files, stageAs: 'refs/*')
    path annot, stageAs: 'in/annot'
    path peaks, stageAs: 'in/peaks'
    path genmap_bedgraph, stageAs: 'genmap/*'   // empty list when the config names a bedGraph

    output:
    path 'work/qc', emit: qc
    path 'work/qc/censat_mappability_hist.tsv', emit: hist
    path 'versions.yml', emit: versions

    script:
    def bg = genmap_bedgraph ? "--ref qc.mappability_bedgraph=${genmap_bedgraph}" : ''
    """
    BIN="\$(dirname "\$(command -v task_config.py)")"
    task_config.py --config '${config}' --samplesheet '${samplesheet}' ${ref_args} ${bg} \\
        --set threads=${task.cpus} --set qc.write_mappability_track=true \\
        --out-config task_config.yaml --out-samplesheet task_samples.tsv
    00_setup.py task_config.yaml
    stage_work.sh --link in/annot work/annot
    stage_work.sh --copy in/peaks work/peaks
    bash "\$BIN/steps/14_qc.sh" work/config.env
    ls work/qc/mappability_k*.bedgraph.gz > /dev/null

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 -c 'import platform; print(platform.python_version())')
        numpy: \$(python3 -c 'import numpy; print(numpy.__version__)')
    END_VERSIONS
    """

    stub:
    """
    mkdir -p work/qc && touch work/qc/mappability_k150.bedgraph.gz work/qc/censat_mappability_hist.tsv
    printf '"%s":\\n    python: stub\\n' "${task.process}" > versions.yml
    """
}
