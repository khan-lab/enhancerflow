process HOMER_ANNOTATEPEAKS {
    tag "${meta.id}"
    label 'process_medium'
    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/0f/0fe4a3875b78dce3c66b43fb96489769cc32e55e329e2525d2af09096af2252a/data'
        : 'community.wave.seqera.io/library/bioconductor-deseq2_bioconductor-edger_homer_samtools_pruned:a8f4c58755bb281b'}"

    input:
    tuple val(meta), path(peak)
    path fasta
    path gtf

    output:
    tuple val(meta), path("*annotatePeaks.txt"), emit: txt
    tuple val(meta), path("*annStats.txt"), emit: stats, optional: true
    path "versions.yml", emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    def genome_ref = fasta ? "${fasta}" : "none"
    def gtf_arg = gtf ? "-gtf ${gtf}" : ''
    // HOMER prints no version on the command line: read it from the config.txt of the installation
    // (as HOMER_FINDMOTIFSGENOME does), not from a fixed string that can differ from the container
    """
    homer_version=\$(awk '\$1 == "homer" { sub(/^v/, "", \$2); print \$2 }' \$(dirname \$(readlink -f \$(which annotatePeaks.pl)))/../config.txt)
    if [ -z "\${homer_version}" ]; then
        echo "ERROR: no HOMER version found in the config.txt of the HOMER installation" >&2
        exit 1
    fi

    annotatePeaks.pl \\
        ${peak} \\
        ${genome_ref} \\
        ${args} \\
        ${gtf_arg} \\
        -cpu ${task.cpus} \\
        > ${prefix}.annotatePeaks.txt

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        homer: \${homer_version}
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.annotatePeaks.txt

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        homer: 4.11.1
    END_VERSIONS
    """
}
