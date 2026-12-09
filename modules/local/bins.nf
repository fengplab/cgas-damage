// The bin table (crossrun step 16 without the motif sites, which only the removed motif models used), split so
// each BAM is read in its own task: BIN_ANNOTATE once, BIN_SIGNAL per library. COMPARE_EXTERNAL links the pieces
// back into crossrun's layout (bin/assemble_bins.py).

// Per-bin annotation: repeat / CenSat class, satellite array, distance to array edge, repeat fraction, mean
// per-base mappability, GC and N fraction (bin/bin_table.py annotate).
process BIN_ANNOTATE {
    tag "w${bin_size}"
    container params.containers['cgas-damage-r']

    input:
    tuple val(ref_args), path(ref_files, stageAs: 'refs/*')
    val fasta_name
    path annot, stageAs: 'in/annot'
    path qc, stageAs: 'in/qc'
    val bin_size

    output:
    path "bins/w${bin_size}", emit: annot
    path 'versions.yml', emit: versions

    script:
    """
    MAPPA=\$(ls in/qc/mappability_k*.bedgraph.gz)
    [[ \$(printf '%s\\n' "\$MAPPA" | wc -l) -eq 1 ]] || { echo "expected one mappability track in qc/, found: \$MAPPA" >&2; exit 1; }
    bin_table.py annotate --sizes in/annot/genome.sizes --bin ${bin_size} --out bins \\
        --censat in/annot/censat.class.bed --rmsk in/annot/repeatmasker.class.bed --mappability "\$MAPPA" \\
        --fasta 'refs/${fasta_name}' --fasta-names in/annot/fasta_names.tsv
    [[ -s bins/w${bin_size}/manifest.tsv ]] || { echo "bin annotation wrote no manifest" >&2; exit 1; }

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 -c 'import platform; print(platform.python_version())')
        numpy: \$(python3 -c 'import numpy; print(numpy.__version__)')
        pandas: \$(python3 -c 'import pandas; print(pandas.__version__)')
    END_VERSIONS
    """

    stub:
    """
    mkdir -p bins/w${bin_size} && touch bins/w${bin_size}/manifest.tsv
    printf '"%s":\\n    python: stub\\n' "${task.process}" > versions.yml
    """
}

// Fragment coverage per bin for one BAM: all reads, MAPQ >= bins.unique_mapq, two random halves, fragment length
// (bin/bin_table.py signal; reads streamed from samtools).
process BIN_SIGNAL {
    tag "${name}"
    container params.containers['cgas-damage-r']

    input:
    tuple val(name), path(bam), path(bai)
    path annot, stageAs: 'in/annot'
    val bin_size
    val unique_mapq
    val insert_max

    output:
    path "bins/w${bin_size}/${name}", emit: lib
    path 'versions.yml', emit: versions

    script:
    """
    bin_table.py signal --sizes in/annot/genome.sizes --bin ${bin_size} --out bins --alias in/annot/chrom_alias.tsv \\
        --bam '${bam}' --name '${name}' --unique-mapq ${unique_mapq} --insert-max ${insert_max} --threads ${task.cpus}
    [[ -s 'bins/w${bin_size}/${name}/library.json' ]] || { echo "no library.json for ${name}" >&2; exit 1; }

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 -c 'import platform; print(platform.python_version())')
        samtools: \$(samtools --version | head -n 1 | sed 's/^samtools //')
    END_VERSIONS
    """

    stub:
    """
    mkdir -p 'bins/w${bin_size}/${name}' && echo '{}' > 'bins/w${bin_size}/${name}/library.json'
    printf '"%s":\\n    python: stub\\n' "${task.process}" > versions.yml
    """
}
