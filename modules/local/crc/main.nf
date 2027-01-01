process CRC {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container 'ghcr.io/khan-lab/crc:2.0.0a1'

    input:
    tuple val(meta), path(enhancer_table), path(subpeaks)
    path chrom_dir
    val genome

    output:
    tuple val(meta), path("${prefix}/")                    , emit: output_dir
    tuple val(meta), path("${prefix}/*_CLIQUE_SCORES*.txt"), emit: clique_scores
    tuple val(meta), path("${prefix}/*_DEGREE_TABLE.txt")  , emit: degree_table
    tuple val(meta), path("${prefix}/*_EDGE_LIST.txt")     , emit: edge_list
    path "versions.yml"                                    , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    // crc exits with status 0 after its own errors (e.g. an unsupported genome),
    // so check the genome here and keep the result tables as required outputs.
    def crc_genome = genome.toString().toUpperCase()
    if (!(crc_genome in ['HG19', 'HG38', 'MM10', 'RN6'])) {
        error("CRC supports the genomes HG19, HG38, MM10 and RN6, not '${genome}'")
    }
    """
    # crc keeps the first cliques it meets among those tied at its 100-clique cut, in an order set by Python's string
    # hashing, which changes with every run: a fixed hash seed exports the same cliques every time
    export PYTHONHASHSEED=0
    crc \\
        -e ${enhancer_table} \\
        -g ${crc_genome} \\
        -c ${chrom_dir} \\
        -s ${subpeaks} \\
        -o ${prefix} \\
        -n ${prefix} \\
        ${args}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        crc: \$(python -c "import importlib.metadata as m; print(m.version('crc'))")
    END_VERSIONS
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    mkdir -p ${prefix}
    touch ${prefix}/${prefix}_CLIQUE_SCORES_DEGREE.txt
    touch ${prefix}/${prefix}_DEGREE_TABLE.txt
    touch ${prefix}/${prefix}_EDGE_LIST.txt

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        crc: 2.0.0a1
    END_VERSIONS
    """
}
