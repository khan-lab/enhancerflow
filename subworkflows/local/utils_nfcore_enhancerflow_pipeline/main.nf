//
// Subworkflow with functionality specific to the nf-core/enhancerflow pipeline
//

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT FUNCTIONS / MODULES / SUBWORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { UTILS_NFSCHEMA_PLUGIN     } from '../../nf-core/utils_nfschema_plugin'
include { paramsSummaryMap          } from 'plugin/nf-schema'
include { samplesheetToList         } from 'plugin/nf-schema'
include { paramsHelp                } from 'plugin/nf-schema'
include { completionEmail           } from '../../nf-core/utils_nfcore_pipeline'
include { completionSummary         } from '../../nf-core/utils_nfcore_pipeline'
include { imNotification            } from '../../nf-core/utils_nfcore_pipeline'
include { UTILS_NFCORE_PIPELINE     } from '../../nf-core/utils_nfcore_pipeline'
include { UTILS_NEXTFLOW_PIPELINE   } from '../../nf-core/utils_nextflow_pipeline'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    SUBWORKFLOW TO INITIALISE PIPELINE
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow PIPELINE_INITIALISATION {

    take:
    version           // boolean: Display version and exit
    validate_params   // boolean: Boolean whether to validate parameters against the schema at runtime
    monochrome_logs   // boolean: Do not use coloured log outputs
    nextflow_cli_args //   array: List of positional nextflow CLI args
    outdir            //  string: The output directory where the results will be saved
    input             //  string: Path to input samplesheet
    contrastsheet     //  string: Path to contrastsheet (optional)
    help              // boolean: Display help message and exit
    help_full         // boolean: Show the full help message
    show_hidden       // boolean: Show hidden parameters in the help message

    main:

    ch_versions = channel.empty()

    //
    // Print version and exit if required and dump pipeline parameters to JSON file
    //
    UTILS_NEXTFLOW_PIPELINE (
        version,
        true,
        outdir,
        workflow.profile.tokenize(',').intersect(['conda', 'mamba']).size() >= 1
    )

    //
    // Validate parameters and generate parameter summary to stdout
    //
    before_text = """
-\033[2m----------------------------------------------------\033[0m-
                                        \033[0;32m,--.\033[0;30m/\033[0;32m,-.\033[0m
\033[0;34m        ___     __   __   __   ___     \033[0;32m/,-._.--~\'\033[0m
\033[0;34m  |\\ | |__  __ /  ` /  \\ |__) |__         \033[0;33m}  {\033[0m
\033[0;34m  | \\| |       \\__, \\__/ |  \\ |___     \033[0;32m\\`-._,-`-,\033[0m
                                        \033[0;32m`._,._,\'\033[0m
\033[0;35m  nf-core/enhancerflow ${workflow.manifest.version}\033[0m
-\033[2m----------------------------------------------------\033[0m-
"""
    after_text = """${workflow.manifest.doi ? "\n* The pipeline\n" : ""}${workflow.manifest.doi.tokenize(",").collect { doi -> "    https://doi.org/${doi.trim().replace('https://doi.org/','')}"}.join("\n")}${workflow.manifest.doi ? "\n" : ""}
* The nf-core framework
    https://doi.org/10.1038/s41587-020-0439-x

* Software dependencies
    https://github.com/nf-core/enhancerflow/blob/master/CITATIONS.md
"""
    command = "nextflow run ${workflow.manifest.name} -profile <docker/singularity/.../institute> --input samplesheet.csv --outdir <OUTDIR>"

    UTILS_NFSCHEMA_PLUGIN (
        workflow,
        validate_params,
        null,
        help,
        help_full,
        show_hidden,
        before_text,
        after_text,
        command
    )

    //
    // Check config provided to the pipeline
    //
    UTILS_NFCORE_PIPELINE (
        nextflow_cli_args
    )

    //
    // Custom validation for pipeline parameters
    //
    validateInputParameters()

    //
    // Create channel from input file provided through params.input
    //

    channel
        .fromList(samplesheetToList(params.input, "${projectDir}/assets/schema_input.json"))
        .map {
            meta, peaks, bam, control_bam ->
                def meta_clone = meta.clone()
                def control = control_bam ?: []
                return [ meta_clone, peaks, bam, control ]
        }
        .view { meta, peaks, bam, control ->
            if (params.debug_meta) {
                return """
                ╔═══════════════════════════════════════════════════════════════════════════════
                ║ Sample Metadata Debug (--debug_meta)
                ╠═══════════════════════════════════════════════════════════════════════════════
                ║ meta.id:        ${meta.id}
                ║ meta.condition: ${meta.condition ?: 'NOT SET'}
                ║ meta.timepoint: ${meta.timepoint ?: 'NOT SET'}
                ║ peaks:          ${peaks}
                ║ bam:            ${bam}
                ║ control_bam:    ${control ?: 'NOT PROVIDED'}
                ╚═══════════════════════════════════════════════════════════════════════════════
                """.stripIndent()
            }
        }
        .set { ch_samplesheet }

    // Parse contrastsheet if provided
    ch_contrastsheet = Channel.empty()
    if (contrastsheet) {
        PARSE_CONTRASTSHEET(
            contrastsheet,
            ch_samplesheet
        )
        ch_contrastsheet = PARSE_CONTRASTSHEET.out.contrasts
    }

    emit:
    samplesheet   = ch_samplesheet
    contrastsheet = ch_contrastsheet
    versions      = ch_versions
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    SUBWORKFLOW FOR PIPELINE COMPLETION
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow PIPELINE_COMPLETION {

    take:
    email           //  string: email address
    email_on_fail   //  string: email address sent on pipeline failure
    plaintext_email // boolean: Send plain-text email instead of HTML
    outdir          //    path: Path to output directory where results will be published
    monochrome_logs // boolean: Disable ANSI colour codes in log output
    hook_url        //  string: hook URL for notifications
    multiqc_report  //  string: Path to MultiQC report

    main:
    summary_params = paramsSummaryMap(workflow, parameters_schema: "nextflow_schema.json")
    def multiqc_reports = multiqc_report.toList()

    //
    // Completion email and summary
    //
    workflow.onComplete {
        if (email || email_on_fail) {
            completionEmail(
                summary_params,
                email,
                email_on_fail,
                plaintext_email,
                outdir,
                monochrome_logs,
                multiqc_reports.getVal(),
            )
        }

        completionSummary(monochrome_logs)
        if (hook_url) {
            imNotification(summary_params, hook_url)
        }
    }

    workflow.onError {
        log.error "Pipeline failed. Please refer to troubleshooting docs: https://nf-co.re/docs/usage/troubleshooting"
    }
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
//
// Check and validate pipeline parameters
//
def validateInputParameters() {
    genomeExistsError()
}

//
// Validate channels from input samplesheet
//
def validateInputSamplesheet(input) {
    // Basic validation for ChIP-seq inputs
    // This function can be extended with additional validation logic
    // For now, the nf-schema plugin handles most validation
    return input
}
//
// Get attribute from genome config file e.g. fasta
//
def getGenomeAttribute(attribute) {
    if (params.genomes && params.genome && params.genomes.containsKey(params.genome)) {
        if (params.genomes[ params.genome ].containsKey(attribute)) {
            return params.genomes[ params.genome ][ attribute ]
        }
    }
    return null
}

//
// Exit pipeline if incorrect --genome key provided
//
def genomeExistsError() {
    if (params.genomes && params.genome && !params.genomes.containsKey(params.genome)) {
        def error_string = "~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~\n" +
            "  Genome '${params.genome}' not found in any config files provided to the pipeline.\n" +
            "  Currently, the available genome keys are:\n" +
            "  ${params.genomes.keySet().join(", ")}\n" +
            "~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~"
        error(error_string)
    }
}
//
// Tools to cite: [tool name in the software versions, in-text citation, reference].
// A tool is cited when it is in the collated software versions, i.e. when it ran.
//
def toolReferences(tools_used) {
    def refs = [
        ['samtools',
            "SAMtools (Danecek et al. 2021)",
            "Danecek P, Bonfield JK, Liddle J, Marshall J, Ohan V, Pollard MO, Whitwham A, Keane T, McCarthy SA, Davies RM, Li H. Twelve years of SAMtools and BCFtools. GigaScience. 2021;10(2):giab008. doi: <a href='https://doi.org/10.1093/gigascience/giab008'>10.1093/gigascience/giab008</a>"],
        ['rose2',
            "ROSE2 (Lov&eacute;n et al. 2013; Whyte et al. 2013)",
            "Lov&eacute;n J, Hoke HA, Lin CY, Lau A, Orlando DA, Vakoc CR, Bradner JE, Lee TI, Young RA. Selective inhibition of tumor oncogenes by disruption of super-enhancers. Cell. 2013;153(2):320-334. doi: <a href='https://doi.org/10.1016/j.cell.2013.03.036'>10.1016/j.cell.2013.03.036</a>"],
        ['rose2',
            "",
            "Whyte WA, Orlando DA, Hnisz D, Abraham BJ, Lin CY, Kagey MH, Rahl PB, Lee TI, Young RA. Master transcription factors and mediator establish super-enhancers at key cell identity genes. Cell. 2013;153(2):307-319. doi: <a href='https://doi.org/10.1016/j.cell.2013.03.035'>10.1016/j.cell.2013.03.035</a>"],
        ['deeptools',
            "deepTools (Ram&iacute;rez et al. 2016)",
            "Ram&iacute;rez F, Ryan DP, Gr&uuml;ning B, Bhardwaj V, Kilpert F, Richter AS, Heyne S, D&uuml;ndar F, Manke T. deepTools2: a next generation web server for deep-sequencing data analysis. Nucleic Acids Res. 2016;44(W1):W160-W165. doi: <a href='https://doi.org/10.1093/nar/gkw257'>10.1093/nar/gkw257</a>"],
        ['bedtools',
            "BEDTools (Quinlan and Hall 2010)",
            "Quinlan AR, Hall IM. BEDTools: a flexible suite of utilities for comparing genomic features. Bioinformatics. 2010;26(6):841-842. doi: <a href='https://doi.org/10.1093/bioinformatics/btq033'>10.1093/bioinformatics/btq033</a>"],
        ['homer',
            "HOMER (Heinz et al. 2010)",
            "Heinz S, Benner C, Spann N, Bertolino E, Lin YC, Laslo P, Cheng JX, Murre C, Singh H, Glass CK. Simple combinations of lineage-determining transcription factors prime cis-regulatory elements required for macrophage and B cell identities. Mol Cell. 2010;38(4):576-589. doi: <a href='https://doi.org/10.1016/j.molcel.2010.05.004'>10.1016/j.molcel.2010.05.004</a>"],
        ['meme',
            "the MEME Suite (Bailey et al. 2015): FIMO (Grant et al. 2011) and SEA (Bailey and Grant 2021)",
            "Bailey TL, Johnson J, Grant CE, Noble WS. The MEME Suite. Nucleic Acids Res. 2015;43(W1):W39-W49. doi: <a href='https://doi.org/10.1093/nar/gkv416'>10.1093/nar/gkv416</a>"],
        ['meme',
            "",
            "Grant CE, Bailey TL, Noble WS. FIMO: scanning for occurrences of a given motif. Bioinformatics. 2011;27(7):1017-1018. doi: <a href='https://doi.org/10.1093/bioinformatics/btr064'>10.1093/bioinformatics/btr064</a>"],
        ['meme',
            "",
            "Bailey TL, Grant CE. SEA: Simple Enrichment Analysis of motifs. bioRxiv. 2021. doi: <a href='https://doi.org/10.1101/2021.08.23.457422'>10.1101/2021.08.23.457422</a>"],
        ['rgreat',
            "rGREAT (Gu and H&uuml;bschmann 2023), an implementation of GREAT (McLean et al. 2010)",
            "Gu Z, H&uuml;bschmann D. rGREAT: an R/Bioconductor package for functional enrichment on genomic regions. Bioinformatics. 2023;39(1):btac745. doi: <a href='https://doi.org/10.1093/bioinformatics/btac745'>10.1093/bioinformatics/btac745</a>"],
        ['rgreat',
            "",
            "McLean CY, Bristor D, Hiller M, Clarke SL, Schaar BT, Lowe CB, Wenger AM, Bejerano G. GREAT improves functional interpretation of cis-regulatory regions. Nat Biotechnol. 2010;28(5):495-501. doi: <a href='https://doi.org/10.1038/nbt.1630'>10.1038/nbt.1630</a>"],
        ['crc',
            "CRC (Saint-Andr&eacute; et al. 2016)",
            "Saint-Andr&eacute; V, Federation AJ, Lin CY, Abraham BJ, Reddy J, Lee TI, Bradner JE, Young RA. Models of human core transcriptional regulatory circuitries. Genome Res. 2016;26(3):385-396. doi: <a href='https://doi.org/10.1101/gr.197590.115'>10.1101/gr.197590.115</a>"],
        ['intervene',
            "Intervene (Khan and Mathelier 2017)",
            "Khan A, Mathelier A. Intervene: a tool for intersection and visualization of multiple gene or genomic region sets. BMC Bioinformatics. 2017;18:287. doi: <a href='https://doi.org/10.1186/s12859-017-1708-7'>10.1186/s12859-017-1708-7</a>"],
        ['multiqc',
            "MultiQC (Ewels et al. 2016)",
            "Ewels P, Magnusson M, Lundin S, K&auml;ller M. MultiQC: summarize analysis results for multiple tools and samples in a single report. Bioinformatics. 2016;32(19):3047-3048. doi: <a href='https://doi.org/10.1093/bioinformatics/btw354'>10.1093/bioinformatics/btw354</a>"],
    ]
    // MultiQC makes the report, so it is cited before its own version is collected
    return refs.findAll { ref -> ref[0] == 'multiqc' || ref[0] in tools_used }
}

//
// Tool names in the collated software versions YAML (the keys of its indented lines)
//
def toolsInVersions(versions_yaml) {
    return versions_yaml.readLines()
        .findAll { line -> line.startsWith(' ') && line.contains(':') }
        .collect { line -> line.trim().tokenize(':')[0].trim() }
        .toSet()
}

//
// Generate methods description for MultiQC
//
def toolCitationText(tools_used) {
    def tools = toolReferences(tools_used).collect { ref -> ref[1] }.findAll { text -> text }
    return "Tools used in the workflow included: ${tools.join(', ')}."
}

def toolBibliographyText(tools_used) {
    return toolReferences(tools_used).collect { ref -> "<li>${ref[2]}</li>" }.join(' ')
}

def methodsDescriptionText(mqc_methods_yaml, tools_used) {
    // Convert  to a named map so can be used as with familiar NXF ${workflow} variable syntax in the MultiQC YML file
    def meta = [:]
    meta.workflow = workflow.toMap()
    meta["manifest_map"] = workflow.manifest.toMap()

    // Pipeline DOI
    if (meta.manifest_map.doi) {
        // Using a loop to handle multiple DOIs
        // Removing `https://doi.org/` to handle pipelines using DOIs vs DOI resolvers
        // Removing ` ` since the manifest.doi is a string and not a proper list
        def temp_doi_ref = ""
        def manifest_doi = meta.manifest_map.doi.tokenize(",")
        manifest_doi.each { doi_ref ->
            temp_doi_ref += "(doi: <a href=\'https://doi.org/${doi_ref.replace("https://doi.org/", "").replace(" ", "")}\'>${doi_ref.replace("https://doi.org/", "").replace(" ", "")}</a>), "
        }
        meta["doi_text"] = temp_doi_ref.substring(0, temp_doi_ref.length() - 2)
    } else meta["doi_text"] = ""
    meta["nodoi_text"] = meta.manifest_map.doi ? "" : "<li>If available, make sure to update the text to include the Zenodo DOI of version of the pipeline used. </li>"

    // Tool references (only the tools that this run used)
    meta["tool_citations"] = toolCitationText(tools_used)
    meta["tool_bibliography"] = toolBibliographyText(tools_used)


    def methods_text = mqc_methods_yaml.text

    def engine =  new groovy.text.SimpleTemplateEngine()
    def description_html = engine.createTemplate(methods_text).make(meta)

    return description_html.toString()
}

//
// Generate group_id from meta based on condition and timepoint
//
def getGroupId(meta) {
    if (meta.timepoint != null && meta.timepoint != "") {
        return "${meta.condition}:${meta.timepoint}"
    } else if (meta.condition != null) {
        return meta.condition
    } else {
        return meta.id
    }
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    SUBWORKFLOW: Parse and validate contrastsheet
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow PARSE_CONTRASTSHEET {

    take:
    contrastsheet_file  // path: contrastsheet CSV file
    ch_samples          // channel: [ meta, peaks, bam, control_bam ]

    main:

    // Read and validate contrastsheet structure
    ch_contrasts_raw = Channel
        .fromList(samplesheetToList(contrastsheet_file, "${projectDir}/assets/schema_contrastsheet.json"))
        .map { meta, case_group, control_group ->
            [meta.contrast_id, case_group, control_group]
        }

    // Create group_id mapping from samples
    ch_sample_groups = ch_samples
        .map { meta, peaks, bam, control ->
            def group_id = getGroupId(meta)
            [group_id, meta.id, meta, peaks, bam, control]
        }
        .groupTuple(by: 0)
        .map { group_id, sample_ids, metas, peaks_list, bam_list, control_list ->
            [group_id, sample_ids, metas[0], peaks_list, bam_list, control_list]
        }

    // Get list of all available groups for validation
    ch_available_groups = ch_sample_groups
        .map { group_id, sample_ids, meta, peaks, bams, controls -> group_id }
        .collect()

    // Validate contrasts against available groups
    ch_validated_contrasts = ch_contrasts_raw
        .combine(ch_available_groups)
        .map { contrast_id, case_group, control_group, all_groups ->
            if (!all_groups.contains(case_group)) {
                error("Contrast '${contrast_id}': Case group '${case_group}' not found in samplesheet. Available groups: ${all_groups.join(', ')}")
            }
            if (!all_groups.contains(control_group)) {
                error("Contrast '${contrast_id}': Control group '${control_group}' not found in samplesheet. Available groups: ${all_groups.join(', ')}")
            }
            [contrast_id, case_group, control_group]
        }

    // Join contrasts with their sample information
    ch_contrast_data = ch_validated_contrasts
        .combine(ch_sample_groups)
        .filter { contrast_id, case_group, control_group, group_id, sample_ids, meta, peaks, bams, controls ->
            group_id == case_group
        }
        .map { contrast_id, case_group, control_group, case_group_id, case_sample_ids, case_meta, case_peaks, case_bams, case_controls ->
            [contrast_id, case_group, control_group, case_sample_ids, case_peaks, case_bams]
        }
        .combine(ch_sample_groups)
        .filter { contrast_id, case_group, control_group, case_sample_ids, case_peaks, case_bams, group_id, sample_ids, meta, peaks, bams, controls ->
            group_id == control_group
        }
        .map { contrast_id, case_group, control_group, case_sample_ids, case_peaks, case_bams, control_group_id, control_sample_ids, control_meta, control_peaks, control_bams, control_controls ->
            def meta = [
                id: contrast_id,
                contrast_id: contrast_id,
                case_group: case_group,
                control_group: control_group
            ]
            [meta, case_sample_ids, control_sample_ids]
        }

    emit:
    contrasts = ch_contrast_data       // channel: [ meta(id, contrast_id, case_group, control_group), case_sample_ids, control_sample_ids ]
    groups    = ch_sample_groups       // channel: [ group_id, sample_ids, meta, peaks, bams, controls ]
}
