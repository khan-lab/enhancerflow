process SPLIT_FASTA {
    tag "${fasta.baseName}"
    label 'process_single'

    conda "conda-forge::python=3.9"
    container "biocontainers/python:3.9"

    input:
    path fasta

    output:
    path "chroms"      , emit: chrom_dir
    path "versions.yml", emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    // One FASTA per sequence (chroms/<name>.fa), re-wrapped at 50 bases per line:
    // crc reads sequence by byte offset and assumes 50-base lines.
    template 'split_fasta.py'

    stub:
    """
    mkdir -p chroms
    touch chroms/chr1.fa

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: 3.9
    END_VERSIONS
    """
}
