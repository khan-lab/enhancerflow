/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    SUBWORKFLOW: Core Regulatory Circuitry Analysis with CRC
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { SPLIT_FASTA       } from '../../../modules/local/split_fasta/main'
include { REFSEQ_TO_SYMBOLS } from '../../../modules/local/refseq_to_symbols/main'
include { CRC               } from '../../../modules/local/crc/main'

workflow CRC_ANALYSIS {

    take:
    ch_region_to_gene  // channel: [ meta, SE REGION_TO_GENE table ] (ROSE2, RefSeq IDs)
    ch_all_enhancers   // channel: [ meta, AllStitched table ] (ROSE2 calls)
    ch_gene_to_region  // channel: [ meta, SE GENE_TO_REGION table ] (ROSE2)
    ch_peaks           // channel: [ meta, peaks ] (crc searches for motifs in the peaks inside each SE)
    ch_fasta           // channel: path(fasta)
    ch_gtf             // channel: path(gtf) or [] (RefSeq GTF, to convert more IDs)
    genome             // val: genome name

    main:
    ch_versions = Channel.empty()

    //
    // One FASTA per chromosome, 50 bases per line (crc needs a chromosome folder)
    //
    SPLIT_FASTA (
        ch_fasta
    )
    ch_versions = ch_versions.mix(SPLIT_FASTA.out.versions)

    //
    // A header alone means no super-enhancers only if ROSE2 called none.
    //
    ch_region_to_gene_se = ch_region_to_gene
        .join(ch_all_enhancers, by: [0], failOnMismatch: true, failOnDuplicate: true)
        .filter { meta, table, calls ->
            def called = superRegions(meta.id, calls, false)
            def mapped = superRegions(meta.id, table, true)
            if (mapped != called) {
                error("ROSE2 super-enhancers disagree for sample ${meta.id} (called: ${called.size()}, mapped: ${mapped.size()})")
            }
            if (called.isEmpty()) {
                log.warn("No super-enhancers in sample ${meta.id}: CRC is skipped for it")
            }
            !called.isEmpty()
        }
        .map { meta, table, _calls -> [meta, table] }

    // Replace ROSE2's RefSeq IDs with gene symbols (crc matches TFs by symbol)
    REFSEQ_TO_SYMBOLS (
        ch_region_to_gene_se.join(ch_gene_to_region, by: [0]),
        ch_gtf
    )
    ch_versions = ch_versions.mix(REFSEQ_TO_SYMBOLS.out.versions.first())

    //
    // Run CRC
    //
    CRC (
        REFSEQ_TO_SYMBOLS.out.table.join(ch_peaks, by: [0]),
        SPLIT_FASTA.out.chrom_dir,
        genome
    )
    ch_versions = ch_versions.mix(CRC.out.versions.first())

    emit:
    output_dir    = CRC.out.output_dir     // channel: [ meta, dir ]
    clique_scores = CRC.out.clique_scores  // channel: [ meta, txt ]
    degree_table  = CRC.out.degree_table   // channel: [ meta, txt ]
    edge_list     = CRC.out.edge_list      // channel: [ meta, txt ]
    versions      = ch_versions            // channel: [ path ]
}

// Match the shared region fields and rank, independent of row order and BAM column names.
def superRegions(sample, table, gene_map) {
    def region = ['REGION_ID', 'CHROM', 'START', 'STOP', 'NUM_LOCI', 'CONSTITUENT_SIZE']
    def genes = ['OVERLAP_GENES', 'PROXIMAL_GENES', 'CLOSEST_GENE']
    def label = "ROSE2 ${table.name} for sample ${sample}"
    def calls = [:]
    def width = 0
    table.eachLine { line ->
        if (!line.trim() || line.startsWith('#')) return
        def fields = line.split('\t', -1).toList()
        if (!width) {
            if (fields.size() < 9 || fields.take(6) != region || fields.takeRight(2) != ['stitchedPeakRank', 'isSuper'] ||
                (gene_map && fields[6..-3] != genes)) {
                error("Invalid header in ${label}")
            }
            width = fields.size()
            return
        }
        if (fields.size() != width || !fields[0].trim() || !fields[1].trim() ||
            !fields[2..5].every { value -> value.isInteger() } || !fields[-2].isInteger() ||
            !(fields[-1] in ['0', '1']) || (gene_map && fields[-1] != '1')) {
            error("Invalid row in ${label}")
        }
        if (fields[-1] == '1') {
            if (calls.containsKey(fields[0])) {
                error("Duplicate super-enhancer ${fields[0]} in ${label}")
            }
            calls[fields[0]] = fields[1..5] + fields[-2]
        }
    }
    if (!width) {
        error("Missing header in ${label}")
    }
    return calls
}
