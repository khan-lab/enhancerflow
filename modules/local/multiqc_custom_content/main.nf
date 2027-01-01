process MULTIQC_CUSTOM_CONTENT {
    label 'process_single'

    conda "conda-forge::python=3.9"
    container "biocontainers/python:3.9"

    input:
    path samples                       // samples.jsonl: one JSON object per sample (id, condition, timepoint)
    val  manifest                      // JSON list of [sample, kind] pairs, in the order of `files`
    path files, stageAs: 'inputs/f?/*' // one pipeline output (file or folder) per manifest entry

    output:
    path "*_mqc.json"   , emit: mqc_files
    path "versions.yml" , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    // Thresholds and list sizes can be changed with ext.args (see the template's SETTINGS)
    template 'multiqc_custom_content.py'

    stub:
    """
    echo '{"id": "enhancerflow_stub", "section_name": "EnhancerFlow (stub)", "plot_type": "html", "data": "stub run"}' > enhancerflow_stub_mqc.json

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: 3.9
    END_VERSIONS
    """
}
