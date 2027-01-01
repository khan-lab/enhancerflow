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
- Stopped publishing the sorted comparison BEDs (intermediate files)
- Fixed HOMER_ANNOTATEPEAKS reporting HOMER `4.11` whatever its container holds: it reads the version from HOMER's `config.txt`, as HOMER_FINDMOTIFSGENOME does (nf-core module patch, which also records the module's earlier local change)
- Fixed the log message when only one sample has a condition (it said that no sample had one)

### `Dependencies`

- nf-schema 2.7.3 (was 2.5.1): with the strict syntax parser, boolean and integer parameters given on the command line (e.g. `--skip_motifs`) reach nf-schema as strings, which 2.5.1 rejects and 2.7.3 casts to their schema types
- Nextflow 25.10.0 or later (was 25.04.0), which nf-schema 2.7.3 requires
- MEME suite (FIMO, SEA) via `ghcr.io/khan-lab/meme`
- HOMER v5.1 via `docker.io/asntech/homer:v5.1`
- nf-core `find/concatenate` module

### `Deprecated`

## v1.0.0dev - [date]

Initial release of nf-core/enhancerflow, created with the [nf-core](https://nf-co.re/) template.

### `Added`

### `Fixed`

### `Dependencies`

### `Deprecated`
