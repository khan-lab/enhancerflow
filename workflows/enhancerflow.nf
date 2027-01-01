/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT MODULES / SUBWORKFLOWS / FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { MULTIQC                     } from '../modules/nf-core/multiqc/main'
include { paramsSummaryMap            } from 'plugin/nf-schema'
include { paramsSummaryMultiqc        } from '../subworkflows/nf-core/utils_nfcore_pipeline'
include { softwareVersionsToYAML      } from '../subworkflows/nf-core/utils_nfcore_pipeline'
include { methodsDescriptionText      } from '../subworkflows/local/utils_nfcore_enhancerflow_pipeline'
include { toolsInVersions             } from '../subworkflows/local/utils_nfcore_enhancerflow_pipeline'
include { SAMTOOLS_INDEX              } from '../modules/nf-core/samtools/index/main'
include { SAMTOOLS_FLAGSTAT           } from '../modules/nf-core/samtools/flagstat/main'

include { SUPERENHANCER_CALLING       } from '../subworkflows/local/superenhancer_calling/main'
include { VISUALIZATION               } from '../subworkflows/local/visualization/main'
include { MOTIF_ANALYSIS              } from '../subworkflows/local/motif_analysis/main'
include { CRC_ANALYSIS                } from '../subworkflows/local/crc_analysis/main'
include { FUNCTIONAL_ANNOTATION       } from '../subworkflows/local/functional_annotation/main'
include { COMPARISON                  } from '../subworkflows/local/comparison/main'
include { GENERATE_DESIGN_SUMMARY     } from '../modules/local/generate_design_summary/main'
include { FRIP_SCORE                  } from '../modules/local/frip_score/main'
include { MULTIQC_CUSTOM_CONTENT      } from '../modules/local/multiqc_custom_content/main'
include { UNIQUE_PEAK_NAMES           } from '../modules/local/unique_peak_names/main'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow ENHANCERFLOW {

    take:
    ch_samplesheet   // channel: [ meta, peaks, bam, control_bam ]
    ch_contrastsheet // channel: [ meta, case_ids, control_ids ] or empty

    main:

    ch_versions = Channel.empty()
    ch_multiqc_files = Channel.empty()
    ch_homer_se      = Channel.empty()
    ch_great         = Channel.empty()
    ch_sea_se        = Channel.empty()
    ch_crc           = Channel.empty()
    ch_correlation   = Channel.empty()
    ch_comparison_ses = Channel.empty()
    ch_intervene      = Channel.empty()
    ch_profile_tables      = Channel.empty()
    ch_fingerprint_metrics = Channel.empty()

    //
    // Generate design summary if contrastsheet provided
    //
    if (params.contrastsheet) {
        GENERATE_DESIGN_SUMMARY (
            ch_contrastsheet
        )
        ch_versions = ch_versions.mix(GENERATE_DESIGN_SUMMARY.out.versions)
    }

    //
    // Prepare genome files
    //
    ch_fasta = params.fasta ? Channel.value(file(params.fasta, checkIfExists: true)) : Channel.value([])
    ch_gtf   = params.gtf   ? Channel.value(file(params.gtf, checkIfExists: true))   : Channel.value([])

    //
    // MODULE: one plain peak file per sample in which every peak has a unique name
    // (ROSE2 merges peaks that share a name; ROSE_TO_BEDS and CRC do not read gzip)
    //
    UNIQUE_PEAK_NAMES (
        ch_samplesheet.map { meta, peaks, _bam, _control_bam -> [meta, peaks] }
    )
    ch_versions = ch_versions.mix(UNIQUE_PEAK_NAMES.out.versions.first())
    UNIQUE_PEAK_NAMES.out.mapping.subscribe { meta, mapping ->
        log.warn "Peak names in the peak file of '${meta.id}' are missing or repeated: every peak was renamed peak_<n> in file order (old and new names: ${params.outdir}/rose2/${meta.id}/${mapping.name})"
    }
    ch_samples = ch_samplesheet
        .map { meta, _peaks, bam, control_bam -> [meta, bam, control_bam] }
        .join(UNIQUE_PEAK_NAMES.out.peaks, by: [0])
        .map { meta, bam, control_bam, peaks -> [meta, peaks, bam, control_bam] }

    //
    // SUBWORKFLOW: Super-Enhancer Calling with ROSE2
    //
    SUPERENHANCER_CALLING (
        ch_samples,
        //ch_gtf,
        params.genome
    )
    ch_versions = ch_versions.mix(SUPERENHANCER_CALLING.out.versions)

    //
    // MODULES: QC for the report - alignment statistics and fraction of reads in peaks (FRiP)
    //
    SAMTOOLS_FLAGSTAT (
        ch_samplesheet.map { meta, _peaks, bam, _control_bam -> [meta, bam, []] }
    )

    FRIP_SCORE (
        ch_samples.map { meta, peaks, bam, _control_bam -> [meta, bam, peaks] }
    )
    ch_versions = ch_versions.mix(FRIP_SCORE.out.versions.first())

    //
    // SUBWORKFLOW: Visualization with deepTools (and the read-enrichment fingerprint)
    //
    if (!params.skip_visualization) {
        // Index BAMs for visualization
        ch_bams_for_viz = ch_samplesheet
            .map { meta, peaks, bam, control_bam -> [meta, bam] }

        SAMTOOLS_INDEX (
            ch_bams_for_viz
        )

        // Combine BAMs with their indices
        ch_bams_indexed = ch_bams_for_viz
            .join(SAMTOOLS_INDEX.out.bai, by: 0)
            .map { meta, bam, bai -> [meta, bam, bai] }

        VISUALIZATION (
            ch_bams_indexed,
            SUPERENHANCER_CALLING.out.ses,
            SUPERENHANCER_CALLING.out.tes
        )
        ch_versions = ch_versions.mix(VISUALIZATION.out.versions)
        ch_multiqc_files = ch_multiqc_files.mix(VISUALIZATION.out.fingerprint_counts.map { _meta, txt -> txt })
        ch_profile_tables      = VISUALIZATION.out.profile_tables
        ch_fingerprint_metrics = VISUALIZATION.out.fingerprint_metrics
    }

    //
    // Prepare motif database (default uses container-internal JASPAR path)
    //
    ch_motif_db = params.motif_db ? Channel.value(file(params.motif_db, checkIfExists: true)) : Channel.value([])

    //
    // SUBWORKFLOW: Motif Analysis with HOMER, FIMO, and SEA
    //
    if (!params.skip_motifs) {
        MOTIF_ANALYSIS (
            SUPERENHANCER_CALLING.out.ses,
            SUPERENHANCER_CALLING.out.ses_constituents,
            SUPERENHANCER_CALLING.out.tes_constituents,
            ch_fasta,
            ch_gtf,
            ch_motif_db,
            params.genome
        )
        ch_versions = ch_versions.mix(MOTIF_ANALYSIS.out.versions)
        ch_homer_se = MOTIF_ANALYSIS.out.homer_motifs_se
        ch_sea_se   = MOTIF_ANALYSIS.out.se_sea
    }

    //
    // SUBWORKFLOW: CRC Analysis with CRC (super-enhancer genes from ROSE2, motifs in the sample's peaks)
    // Needs ROSE2's tables and a genome FASTA; independent of --skip_motifs
    //
    if (!params.skip_crc && !params.skip_rose2 && params.fasta) {
        CRC_ANALYSIS (
            SUPERENHANCER_CALLING.out.super_region_to_gene,
            SUPERENHANCER_CALLING.out.all_enhancers,
            SUPERENHANCER_CALLING.out.super_gene_to_region,
            ch_samples.map { meta, peaks, _bam, _control_bam -> [meta, peaks] },
            ch_fasta,
            ch_gtf,
            params.genome
        )
        ch_versions = ch_versions.mix(CRC_ANALYSIS.out.versions)
        ch_crc      = CRC_ANALYSIS.out.output_dir
    }

    //
    // SUBWORKFLOW: Functional Annotation with rGREAT
    //
    if (!params.skip_great) {
        FUNCTIONAL_ANNOTATION (
            SUPERENHANCER_CALLING.out.ses,
            params.genome
        )
        ch_versions = ch_versions.mix(FUNCTIONAL_ANNOTATION.out.versions)
        ch_great = FUNCTIONAL_ANNOTATION.out.go_results
    }

    //
    // SUBWORKFLOW: Cross-Condition Comparison
    //
    // Requires BAM files with condition metadata
    if (!params.skip_comparison && !params.skip_visualization) {
        // Filter for samples with condition metadata (nf-schema gives [] for a blank or missing condition)
        ch_se_with_conditions = SUPERENHANCER_CALLING.out.ses
            .filter { meta, _bed -> meta.condition }

        ch_te_with_conditions = SUPERENHANCER_CALLING.out.tes
            .filter { meta, _bed -> meta.condition }

        ch_bw_with_conditions = VISUALIZATION.out.bigwigs
            .filter { meta, _bigwig -> meta.condition }

        // Count samples with conditions for logging
        ch_se_with_conditions
            .count()
            .subscribe { count ->
                if (count > 1) {
                    log.info "Running cross-condition comparison analysis on ${count} samples with condition metadata..."
                } else {
                    log.info "Fewer than two samples with condition metadata (${count}). Skipping comparison analysis."
                }
            }

        COMPARISON (
            ch_se_with_conditions,
            ch_te_with_conditions,
            ch_bw_with_conditions,
            params.overlap_fraction
        )
        ch_versions    = ch_versions.mix(COMPARISON.out.versions)
        ch_correlation = COMPARISON.out.correlation_matrix
        // the report's overlap section uses the same samples as the comparison, and links its output
        ch_comparison_ses = ch_se_with_conditions
        ch_intervene      = COMPARISON.out.individual_overlap
    }

    //
    // MODULE: EnhancerFlow sections for MultiQC - General Statistics (QC + key results per sample)
    // and one cross-sample view per analysis. Every input is listed as [sample, kind, file],
    // sorted so that the task hash does not depend on the order in which tasks finish.
    //
    ch_report_inputs = Channel.empty()
        .mix(
            SAMTOOLS_FLAGSTAT.out.flagstat                   .map { meta, f -> [meta.id, 'flagstat', f] },
            FRIP_SCORE.out.txt                               .map { meta, f -> [meta.id, 'frip', f] },
            ch_fingerprint_metrics                           .map { meta, f -> [meta.id, 'fingerprint', f] },
            SUPERENHANCER_CALLING.out.all_enhancers          .map { meta, f -> [meta.id, 'rose2_table', f] },
            SUPERENHANCER_CALLING.out.super_region_to_gene   .map { meta, f -> [meta.id, 'rose2_region_to_gene', f] },
            SUPERENHANCER_CALLING.out.super_gene_to_region   .map { meta, f -> [meta.id, 'rose2_gene_to_region', f] },
            SUPERENHANCER_CALLING.out.super_with_genes       .map { meta, f -> [meta.id, 'rose2_with_genes', f] },
            ch_comparison_ses                                .map { meta, f -> [meta.id, 'se_bed', f] },
            ch_profile_tables                                .map { meta, f -> [meta.id, 'profile', f] },
            ch_homer_se                                      .map { meta, d -> [meta.id, 'homer', d] },
            ch_sea_se                                        .map { meta, f -> [meta.id, 'sea', f] },
            ch_great                                         .map { meta, f -> [meta.id, 'great', f] },
            ch_crc                                           .map { meta, d -> [meta.id, 'crc', d] },
            ch_correlation                                   .map { _meta, f -> ['all', 'correlation', f] },
            ch_intervene                                     .map { _meta, d -> ['all', 'intervene', d] }
        )
        .toSortedList { a, b -> "${a[0]}:${a[1]}".toString() <=> "${b[0]}:${b[1]}".toString() }

    ch_report_samples = ch_samplesheet
        .map { meta, _peaks, _bam, _control_bam ->
            groovy.json.JsonOutput.toJson([id: meta.id, condition: meta.condition ?: null, timepoint: meta.timepoint ?: null])
        }
        .collectFile(name: 'samples.jsonl', newLine: true, sort: true)

    MULTIQC_CUSTOM_CONTENT (
        ch_report_samples,
        ch_report_inputs.map { entries -> groovy.json.JsonOutput.toJson(entries.collect { e -> [e[0], e[1]] }) },
        ch_report_inputs.map { entries -> entries.collect { e -> e[2] } }
    )
    ch_multiqc_files = ch_multiqc_files.mix(MULTIQC_CUSTOM_CONTENT.out.mqc_files.flatten())
    ch_versions = ch_versions.mix(MULTIQC_CUSTOM_CONTENT.out.versions)

    //
    // Collate and save software versions
    //
    def topic_versions = Channel.topic("versions")
        .distinct()
        .branch { entry ->
            versions_file: entry instanceof Path
            versions_tuple: true
        }

    def topic_versions_string = topic_versions.versions_tuple
        .map { process, tool, version ->
            [ process[process.lastIndexOf(':')+1..-1], "  ${tool}: ${version}" ]
        }
        .groupTuple(by:0)
        .map { process, tool_versions ->
            tool_versions.unique().sort()
            "${process}:\n${tool_versions.join('\n')}"
        }

    softwareVersionsToYAML(ch_versions.mix(topic_versions.versions_file))
        .mix(topic_versions_string)
        .collectFile(
            storeDir: "${params.outdir}/pipeline_info",
            name: 'nf_core_'  +  'enhancerflow_software_'  + 'mqc_'  + 'versions.yml',
            sort: true,
            newLine: true
        ).set { ch_collated_versions }

    //
    // MODULE: MultiQC
    //
    ch_multiqc_config        = Channel.fromPath(
        "$projectDir/assets/multiqc_config.yml", checkIfExists: true)
    ch_multiqc_custom_config = params.multiqc_config ?
        Channel.fromPath(params.multiqc_config, checkIfExists: true) :
        Channel.empty()
    ch_multiqc_logo          = params.multiqc_logo ?
        Channel.fromPath(params.multiqc_logo, checkIfExists: true) :
        Channel.empty()

    summary_params      = paramsSummaryMap(
        workflow, parameters_schema: "nextflow_schema.json")
    // the template links this section to github.com/<manifest.name>, which does not exist until the pipeline's
    // repository is decided: the section stays, without the link
    ch_workflow_summary = Channel.value(paramsSummaryMultiqc(summary_params).replaceAll(/(?m)^section_href: .*\n/, ''))
    ch_multiqc_files = ch_multiqc_files.mix(
        ch_workflow_summary.collectFile(name: 'workflow_summary_mqc.yaml'))

    ch_multiqc_custom_methods_description = params.multiqc_methods_description ?
        file(params.multiqc_methods_description, checkIfExists: true) :
        file("$projectDir/assets/methods_description_template.yml", checkIfExists: true)
    // the methods cite the tools in the collated software versions: the tools that ran
    ch_methods_description = ch_collated_versions.map { versions_yaml ->
        methodsDescriptionText(ch_multiqc_custom_methods_description, toolsInVersions(versions_yaml))
    }

    ch_multiqc_files = ch_multiqc_files.mix(ch_collated_versions)
    ch_multiqc_files = ch_multiqc_files.mix(
        ch_methods_description.collectFile(
            name: 'methods_description_mqc.yaml',
            sort: true
        )
    )

    MULTIQC (
        ch_multiqc_files.collect(),
        ch_multiqc_config.toList(),
        ch_multiqc_custom_config.toList(),
        ch_multiqc_logo.toList(),
        [],
        []
    )

    emit:
    multiqc_report = MULTIQC.out.report.toList() // channel: /path/to/multiqc_report.html
    versions       = ch_versions                 // channel: [ path(versions.yml) ]

}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
