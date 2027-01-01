# nf-core/enhancerflow: Changelog

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/)
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## v1.1.0dev - [TBD]

### Major Changes

- Pipeline renamed from nf-core/seia to nf-core/enhancerflow
- Added contrastsheet functionality for differential analysis design
- Added FIMO and SEA motif analysis using MEME suite
- Added ROSE_TO_BEDS module for generating SE/TE BED files and constituent peaks

### `Added`

- Optional `timepoint` column in samplesheet for temporal grouping
- Contrastsheet parameter for defining differential analysis contrasts
- Design summary generation for contrasts
- Contrast-specific comparison analysis in COMPARISON subworkflow
- ROSE_TO_BEDS module to convert ROSE2 output to SE/TE BED files with constituent peaks
- BEDTOOLS_GETFASTA module to extract FASTA sequences from BED regions
- FIMO module for scanning sequences for individual motif occurrences
- SEA module for simple enrichment analysis of known motifs
- `--motif_db` parameter for custom motif database (defaults to JASPAR in MEME container)
- DEEPTOOLS_BAMCOVERAGE step to convert BAMs to bigWigs before computeMatrix
- Both SE and TE BED regions passed to computeMatrix
- `UNIQUE_PEAK_NAMES` module: gives every peak a unique name (`peak_<n>`) when names are missing or repeated, and decompresses gzipped peak files, before ROSE2, ROSE_TO_BEDS, FRIP_SCORE and CRC
- SPLIT_FASTA and REFSEQ_TO_SYMBOLS modules to prepare the CRC inputs (per-chromosome FASTA folder; gene symbols instead of RefSeq IDs)
- QC steps for the report: SAMTOOLS_FLAGSTAT, FRIP_SCORE and deepTools plotFingerprint, published in `qc/`
- MULTIQC_CUSTOM_CONTENT module: one General Statistics row per sample with a pass/warn/fail QC verdict, and one cross-sample section per analysis
- Citations of the tools that ran in the MultiQC methods description
- nf-test for MULTIQC_CUSTOM_CONTENT
- `--fragment_size` (hidden), used by the nf-core plotFingerprint module
- CI job that runs the nf-test tests of the nf-core modules this pipeline patches, which the nf-test configuration skips

### `Fixed`

- Fixed genome parameter overriding CLI values (use Elvis operator in main.nf)
- Fixed Channel.empty() preventing HOMER and COLTRON from running (changed to Channel.value([]))
- Fixed Channel.fromPath() creating queue channels consumed after first use (changed to Channel.value(file()))
- Fixed HOMER_FINDMOTIFSGENOME/ANNOTATEPEAKS to handle empty fasta/gtf gracefully
- Fixed COMPARISON subworkflow name collision in bedtools merge (sort/merge meta.id remapping)
- Added minimum sample guards in COMPARISON subworkflow (skip with <2 samples)
- Guarded CRC_ANALYSIS to only run when fasta is provided
- Fixed GENERATE_DESIGN_SUMMARY not compiling with the strict syntax parser, the default in Nextflow 26.10: its output used `prefix`, which was declared with `def` in the script block (it is now set as in the other local modules)
- Fixed the software versions of HOMER, rGREAT and ROSE2 in the MultiQC report
- Fixed the RGREAT stub not creating its output folder
- Fixed COMPARISON passing several BED files to `bedtools sort` (now concatenated first with FIND_CONCATENATE)
- Fixed the plotCorrelation input: multiBigwigSummary at the union SE regions (nf-core module patched for its BED-file mode)
- Fixed the INTERVENE pairwise options, heatmap output pattern, container tag and version string
- Fixed the COMPARISON selectors in `conf/modules.config`, which did not match the full process names
- Fixed samples with a blank or missing `condition` being compared, alone and as a `no_condition` group: they are now left out of the comparison, which needs condition metadata
- Replaced COLTRON with CRC (linlabcode/CRC): the COLTRON image held Coltron 1.0.2, which has neither the module's options nor hg38
- CRC_ANALYSIS no longer depends on `--skip_motifs` (it has its own motif search); it runs when `--fasta` is given unless `--skip_crc` or `--skip_rose2` is set
- CRC_ANALYSIS warns and skips samples without super-enhancers after checking the mapping table against ROSE2 calls. Invalid or inconsistent tables stop the run.
- CRC runs with a fixed Python hash seed: of the cliques tied at its 100-clique cut, crc exported a different set in each run
- Fixed a custom `--motif_db` reaching only the first sample
- Fixed the deepTools profile and heatmap labels for enhancers ("start"/"end" instead of "TSS"/"TES")
- Fixed the SE and TE FASTA files overwriting each other in `motif_analysis/fasta/`
- Stopped publishing the sorted comparison BEDs (intermediate files)
- Stopped publishing the BAM indexes (copies of inputs)
- Fixed peaks with a missing or repeated name being merged by ROSE2, so that their signal was lost (e.g. ENCODE peak files, whose names are all `.`)
- Fixed gzipped peak files, which the samplesheet accepts, failing in ROSE_TO_BEDS (UNIQUE_PEAK_NAMES now gives every step a decompressed copy)
- Fixed ROSE_TO_BEDS not finding its script in Docker or Singularity unless the inputs shared a folder with the pipeline (the script is now a module binary in `resources/usr/bin`)
- Fixed the BAM index of a sample whose ID ends in `_control` being taken for a control BAM index, which stopped the run (control BAMs are now marked in their meta map)
- Duplicate sample IDs in the samplesheet are now rejected: rows that shared an ID were joined in arbitrary order, so ROSE2 ran once, on the files of one row or a mix of both
- Fixed HOMER_ANNOTATEPEAKS reporting HOMER `4.11` whatever its container holds: it reads the version from HOMER's `config.txt`, as HOMER_FINDMOTIFSGENOME does (nf-core module patch, which also records the module's earlier local change)
- Fixed the log message when only one sample has a condition (it said that no sample had one)
- Fixed the MultiQC report links to github.com/nf-core/enhancerflow and nf-co.re, which do not exist: the report comment and the methods section link to github.com/khan-lab/enhancerflow
- Rewrote the samplesheet section of `docs/usage.md`, which described nf-core's FastQ samplesheet and repeated sample IDs; the samplesheet errors say that a label must not be a number alone
- Added `--skip_rose2` and `--debug_meta` to the parameter schema, removed the unused `fai`, `gene_bed` and `blacklist` parameters, regenerated the nf-core logos at their template sizes and removed a stray `README.md.bak` (nf-core lint)
- Synced the RO-Crate description (`ro-crate-metadata.json`) with `README.md`: it still held the nf-core template README
- Listed in each local subworkflow's `meta.yml` the modules it includes (`components`), nf-core modules as `tool/subtool`; removed `extract_constituents`, which no workflow includes
- Corrected the `input` and `output` sections of the local subworkflows' `meta.yml` files, which no longer matched what the subworkflows take and emit
- Removed the link of the MultiQC report's workflow summary section to github.com/nf-core/enhancerflow, which does not exist, until the pipeline's repository is decided
- `README.md` and `docs/usage.md` say that `--contrastsheet` is not supported in this version: a run with it stops at start-up

### `Dependencies`

- nf-schema 2.7.3 (was 2.5.1): with the strict syntax parser, boolean and integer parameters given on the command line (e.g. `--skip_motifs`) reach nf-schema as strings, which 2.5.1 rejects and 2.7.3 casts to their schema types
- Nextflow 25.10.0 or later (was 25.04.0), which nf-schema 2.7.3 requires
- MEME suite (FIMO, SEA) via `ghcr.io/khan-lab/meme`
- HOMER v5.1 via `docker.io/asntech/homer:v5.1`
- nf-core `find/concatenate` module
- nf-core `samtools/flagstat` module
- CRC 2.0.0a1 via `ghcr.io/khan-lab/crc` (replaces `shin111/coltron`)

### `Deprecated`

- Removed the COLTRON module

## v1.0.0dev - [date]

Initial release of nf-core/enhancerflow, created with the [nf-core](https://nf-co.re/) template.

### `Added`

### `Fixed`

### `Dependencies`

### `Deprecated`
