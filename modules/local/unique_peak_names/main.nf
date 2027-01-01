process UNIQUE_PEAK_NAMES {
    tag "${meta.id}"
    label 'process_single'

    conda "conda-forge::python=3.9"
    container "biocontainers/python:3.9"

    input:
    tuple val(meta), path(peaks)

    output:
    tuple val(meta), path("unique/*")         , emit: peaks
    tuple val(meta), path("*.peak_names.tsv"), emit: mapping, optional: true
    path "versions.yml"                       , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    // ROSE2 merges peaks that share a name (or have none): rename all peaks if any name is missing or repeated
    template 'unique_peak_names.py'

    stub:
    def out_name = peaks.name.endsWith('.gz') ? peaks.name[0..-4] : peaks.name
    """
    mkdir -p unique
    touch unique/${out_name}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: 3.9
    END_VERSIONS
    """
}
