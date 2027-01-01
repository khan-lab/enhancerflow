process REFSEQ_TO_SYMBOLS {
    tag "${meta.id}"
    label 'process_single'

    conda "conda-forge::python=3.9"
    container "biocontainers/python:3.9"

    input:
    tuple val(meta), path(region_to_gene), path(gene_to_region)
    path gtf

    output:
    tuple val(meta), path("*_REGION_TO_GENE_symbols.txt"), emit: table
    path "versions.yml"                                  , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    // ROSE2 lists genes as RefSeq IDs, but crc matches TFs by gene symbol
    template 'refseq_to_symbols.py'

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}_SE_REGION_TO_GENE_symbols.txt

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: 3.9
    END_VERSIONS
    """
}
