process FRIP_SCORE {
    tag "$meta.id"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/samtools:1.22.1--h96c455f_0' :
        'biocontainers/samtools:1.22.1--h96c455f_0' }"

    input:
    tuple val(meta), path(bam), path(peaks)

    output:
    tuple val(meta), path("*.frip.txt"), emit: txt
    path  "versions.yml"               , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args   = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    def unzip  = peaks.name.endsWith('.gz') ? 'gzip -cd' : 'cat'
    // Primary mapped alignments only (-F 0x904: not unmapped, secondary or supplementary);
    // -L counts each read once, however many peaks it overlaps
    """
    reads=\$(samtools view -c -F 0x904 ${args} -@ ${task.cpus} ${bam})
    reads_in_peaks=\$(samtools view -c -F 0x904 ${args} -@ ${task.cpus} -L ${peaks} ${bam})
    peaks=\$(${unzip} ${peaks} | grep -Evc '^(#|track|browser)' || true)

    printf 'sample\\treads\\treads_in_peaks\\tpeaks\\n%s\\t%s\\t%s\\t%s\\n' \\
        "${prefix}" "\$reads" "\$reads_in_peaks" "\$peaks" > ${prefix}.frip.txt

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        samtools: \$(echo \$(samtools --version 2>&1) | sed 's/^.*samtools //; s/Using.*\$//')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    printf 'sample\\treads\\treads_in_peaks\\tpeaks\\n%s\\t1000\\t100\\t10\\n' "${prefix}" > ${prefix}.frip.txt

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        samtools: 1.22.1
    END_VERSIONS
    """
}
