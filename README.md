# enhancerflow

> An nf-core-based Nextflow pipeline for identifying and characterising enhancers and super-enhancers from aligned sequencing data.

[![Nextflow](https://img.shields.io/badge/version-%E2%89%A525.10.0-green?style=flat&logo=nextflow&logoColor=white&color=%230DC09D&link=https%3A%2F%2Fnextflow.io)](https://www.nextflow.io/) [![nf-core template version](https://img.shields.io/badge/nf--core_template-3.5.1-green?style=flat&logo=nfcore&logoColor=white&color=%2324B064&link=https%3A%2F%2Fnf-co.re)](https://github.com/nf-core/tools/releases/tag/3.5.1) [![Docker](https://img.shields.io/badge/Docker-supported-2496ED?logo=docker&logoColor=white)](https://www.docker.com/) [![Conda](https://img.shields.io/badge/Conda-supported-44A833?logo=anaconda&logoColor=white)](https://conda.io/) [![License: MIT](https://img.shields.io/badge/License-MIT-green.svg)](LICENSE)

The pipeline takes sample-level BAM files and peak calls as input. It calls super-enhancers with ROSE2 and can run downstream visualisation, motif analysis, cis-regulatory circuitry analysis, functional annotation, and comparisons between experimental conditions or time points. A MultiQC report and software-version summary are produced for each run.

## Workflow

The main analysis includes:

- Super-enhancer and typical-enhancer identification from peak files using ROSE2
- Signal visualisation with deepTools
- Motif discovery and enrichment analysis with HOMER, FIMO, and SEA
- Core regulatory circuitry analysis with CRC
- Functional annotation with rGREAT
- Optional cross-condition comparison of enhancer sets and signal tracks
- MultiQC reporting and software-version collection

Individual analysis steps can be disabled with the corresponding `--skip_*` parameters.

## Requirements

- Nextflow 25.10.0 or later
- Docker, Singularity, Apptainer, Conda, or another supported execution environment
- Reference genome files, either through a configured iGenomes genome or explicit paths

Containerised execution is recommended for reproducibility.

## Input samplesheet

The input samplesheet is a comma-separated file. The required columns are `sample`, `peaks`, and `bam`. `control_bam` is optional. `condition` groups the samples for the comparison between conditions; `timepoint` is read only by the contrastsheet, which is not supported in this version.
Each `sample` must be unique.
Samples without a `condition` are left out of the cross-condition comparison.
`sample`, `condition` and `timepoint` must be text without spaces: a value made only of digits (e.g. `1`) is read as a number and rejected.

```csv
sample,condition,timepoint,bam,peaks,control_bam
WT_T0_r1,WT,T0,data/WT_T0_r1.bam,data/WT_T0_r1.narrowPeak,data/INPUT_shared.bam
KO_T0_r1,KO,T0,data/KO_T0_r1.bam,data/KO_T0_r1.narrowPeak,data/INPUT_shared.bam
```

Peak files must be in narrowPeak or BED format. BAM files must be coordinate-sorted and accessible from the execution environment.

## Contrastsheet

> [!WARNING]
> The contrastsheet is not supported in this version: a run with `--contrastsheet` stops at start-up, before any
> step runs. Run without it; the comparison between conditions does not need it.

The contrastsheet was meant to define contrasts for a differential analysis, which this version does not have: even with its parsing fixed, it would only write a design summary. Its intended format, not usable now, has `contrast`, `case`, and `control` columns, with groups defined by `condition`, or by `condition:timepoint` when time-point information is available:

```csv
contrast,case,control
KO_vs_WT,KO,WT
```

## Running the pipeline

Using an iGenomes reference genome:

```bash
nextflow run nf-core/enhancerflow \
    -profile docker \
    --input samplesheet.csv \
    --outdir results \
    --genome GRCh38
```

With explicit reference files:

```bash
nextflow run nf-core/enhancerflow \
    -profile docker \
    --input samplesheet.csv \
    --outdir results \
    --fasta /path/to/genome.fa \
    --gtf /path/to/genes.gtf
```

Use `-resume` to continue a previously interrupted run.

For a quick installation check, run the included test profile:

```bash
nextflow run nf-core/enhancerflow -profile test,docker
```

## Outputs

Results are written to the directory specified by `--outdir`. Depending on the enabled analyses, output includes:

- QC: alignment statistics, fraction of reads in peaks (FRiP) and a read-enrichment fingerprint (`qc/`)
- ROSE2 enhancer and super-enhancer calls and constituent regions
- deepTools signal tracks, matrices, and plots
- Motif, CRC, and functional annotation results
- Cross-condition comparison tables and visualisations
- A MultiQC report (`multiqc/`): one General Statistics row per sample with QC and key results
  (pass/warn/fail), then one view across all samples per analysis, each naming the folder with
  the per-sample files
- Pipeline metadata under `pipeline_info/`

## Documentation

See [`docs/usage.md`](docs/usage.md) for additional usage information and [`docs/output.md`](docs/output.md) for output details. Pipeline parameters are defined in [`nextflow_schema.json`](nextflow_schema.json).

## Citations

References for tools used by the pipeline are listed in [`CITATIONS.md`](CITATIONS.md).
