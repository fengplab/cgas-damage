// Optional motif steps (params.run_motifs): crossrun steps 02-05 on the damage samples. Their per-peak motif sites
// feed the motif comparison in COMPARE_PEAKS. MEME Suite lives in its own image (cgas-damage-motifs) because the
// newest MEME cannot share an environment with the newest R (pixi.toml).

// Steps 02 (with 03): peak windows, control sequences from each sample's input BAM, de novo discovery
// (STREME/MEME or XSTREME, motifs.discovery_engine), and the pooled set of discovered motifs.
process MOTIF_DISCOVERY {
    tag "${params.run_name}"
    container params.containers['cgas-damage-motifs']

    publishDir "${params.publish_dir}/${params.run_name}/motifs", mode: 'copy', pattern: 'tables/*.tsv',
        saveAs: { fn -> fn.tokenize('/')[-1] }

    input:
    path config
    path samplesheet
    tuple val(ref_args), path(ref_files, stageAs: 'refs/*')
    path annot, stageAs: 'in/annot'
    path peaks, stageAs: 'in/peaks'
    // every library's BAM and index, in one order; numbered folders because different libraries can share a file
    // name (bin/stage_bams.py links them as bams/<library>.bam)
    tuple val(bam_names), path(bam_bams, stageAs: 'bam_in/?/*'), path(bam_bais, stageAs: 'bai_in/?/*')

    output:
    path 'work/seqs', emit: seqs
    path 'work/motifs', emit: motifs
    path 'work/xstreme', emit: xstreme
    path 'tables/*.tsv', emit: tables
    path 'versions.yml', emit: versions

    script:
    """
    BIN="\$(dirname "\$(command -v task_config.py)")"
    stage_bams.py --out bams --names ${bam_names.join(' ')} --bams ${bam_bams} --bais ${bam_bais}
    task_config.py --config '${config}' --samplesheet '${samplesheet}' ${ref_args} --staged-libs bams \\
        --set threads=${task.cpus} --out-config task_config.yaml --out-samplesheet task_samples.tsv
    00_setup.py task_config.yaml
    stage_work.sh --link in/annot work/annot
    stage_work.sh --copy in/peaks work/peaks
    bash "\$BIN/steps/02_motif_discovery.sh" work/config.env
    [[ -s work/motifs/all_discovered.meme ]] || { echo "motif discovery found no motif" >&2; exit 1; }

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        meme: \$(meme -version)
        python: \$(python3 -c 'import platform; print(platform.python_version())')
        bedtools: \$(bedtools --version | sed 's/^bedtools v//')
        samtools: \$(samtools --version | head -n 1 | sed 's/^samtools //')
    END_VERSIONS
    """

    stub:
    """
    mkdir -p work/seqs work/motifs work/xstreme tables && touch work/motifs/all_discovered.meme tables/xstreme_run_info.tsv
    printf '"%s":\\n    meme: stub\\n' "${task.process}" > versions.yml
    """
}

// Steps 04-05: motif families across samples (Tomtom + clustering), then every sample's peaks scanned with every
// family (FIMO; sites per peak) and compared with the known motif databases (SEA, Tomtom).
process MOTIF_SCAN {
    tag "${params.run_name}"
    container params.containers['cgas-damage-motifs']

    publishDir "${params.publish_dir}/${params.run_name}/motifs", mode: 'copy', pattern: 'published/*',
        saveAs: { fn -> fn.tokenize('/')[-1] }

    input:
    path config
    path samplesheet
    tuple val(ref_args), path(ref_files, stageAs: 'refs/*')
    path annot, stageAs: 'in/annot'
    path peaks, stageAs: 'in/peaks'
    path seqs, stageAs: 'in/seqs'
    path motifs, stageAs: 'in/motifs'

    output:
    path 'work/scan', emit: scan
    path 'work/motifs', emit: motifs
    path 'work/known', emit: known, optional: true
    path 'published/*', emit: published
    path 'versions.yml', emit: versions

    script:
    """
    BIN="\$(dirname "\$(command -v task_config.py)")"
    task_config.py --config '${config}' --samplesheet '${samplesheet}' ${ref_args} \\
        --set threads=${task.cpus} --out-config task_config.yaml --out-samplesheet task_samples.tsv
    00_setup.py task_config.yaml
    stage_work.sh --link in/annot work/annot
    stage_work.sh --copy in/peaks work/peaks
    stage_work.sh --copy in/seqs work/seqs
    stage_work.sh --copy in/motifs work/motifs
    bash "\$BIN/steps/04_motif_families.sh" work/config.env
    bash "\$BIN/steps/05_motif_scan.sh" work/config.env
    ls work/scan/*.peaks.sites.bed.gz > /dev/null
    # families, their representatives and every sample's prevalence in peaks vs background, for the laptop
    mkdir published
    cp work/motifs/families.tsv work/motifs/family_reps.meme work/motifs/family_rep_features.tsv \\
       work/motifs/family_best_p.tsv work/scan/*.summary.tsv published/

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        meme: \$(meme -version)
        R: \$(Rscript -e 'cat(as.character(getRversion()))')
        python: \$(python3 -c 'import platform; print(platform.python_version())')
    END_VERSIONS
    """

    stub:
    """
    mkdir -p work/scan work/motifs published && touch work/scan/stub.peaks.sites.bed.gz published/families.tsv
    printf '"%s":\\n    meme: stub\\n' "${task.process}" > versions.yml
    """
}
