// GenMap single-copy k-mer mappability of the genome (both strands, 0 mismatches), the input of the per-base
// mappability track. Skipped when the config names a ready bedGraph (qc.mappability_bedgraph).
// Flags checked against genmap 1.3.0 --help: index -F <fasta> -I <index dir>; map -K <k> -E <errors> -I <index>
// -O <output prefix> -bg (bedGraph) -T <threads>.
// GenMap only: a biocontainers image, not the project image.
// UNVERIFIED: tag derived from the newest bioconda build (genmap 1.3.0, build h9948957_4); quay.io could not be
// reached from the build session to confirm it resolves.

process GENMAP_INDEX {
    tag "${fasta.name}"
    container 'quay.io/biocontainers/genmap:1.3.0--h9948957_4'

    input:
    path fasta

    output:
    path 'genmap_index', emit: index
    path 'versions.yml', emit: versions

    script:
    """
    genmap index -F '${fasta}' -I genmap_index

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        genmap: \$(genmap --version | awk '/GenMap version/ {print \$3}')
    END_VERSIONS
    """

    stub:
    """
    mkdir -p genmap_index
    printf '"%s":\\n    genmap: stub\\n' "${task.process}" > versions.yml
    """
}

process GENMAP_MAP {
    tag "k=${k}"
    container 'quay.io/biocontainers/genmap:1.3.0--h9948957_4'

    input:
    path index
    val k

    output:
    path "genmap_k${k}.bedgraph", emit: bedgraph
    path 'versions.yml', emit: versions

    script:
    """
    genmap map -K ${k} -E 0 -I '${index}' -O genmap_k${k} -bg -T ${task.cpus}
    # GenMap writes <prefix>.bedgraph, or <prefix>.bg in some versions
    if [[ ! -s genmap_k${k}.bedgraph && -s genmap_k${k}.bg ]]; then mv genmap_k${k}.bg genmap_k${k}.bedgraph; fi
    [[ -s genmap_k${k}.bedgraph ]] || { echo "GenMap wrote no bedGraph" >&2; ls -la >&2; exit 1; }

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        genmap: \$(genmap --version | awk '/GenMap version/ {print \$3}')
    END_VERSIONS
    """

    stub:
    """
    touch genmap_k${k}.bedgraph
    printf '"%s":\\n    genmap: stub\\n' "${task.process}" > versions.yml
    """
}
