# nf-core/enhancerflow: Output

## Introduction

This document describes the files the pipeline writes and how to read the MultiQC report. All paths are relative to the results directory (`--outdir`). Which folders exist depends on the stages that ran (`--skip_*` options, `--fasta` for CRC, at least two samples for the comparison).

```
<outdir>/
├── multiqc/                 report: start here
├── qc/                      alignment statistics, FRiP, read-enrichment fingerprint
├── rose2/                   super-enhancer calls (ROSE2) and SE/TE BED files
├── visualization/           bigWig tracks, deepTools matrices, profiles and heatmaps
├── motif_analysis/          HOMER, FIMO and SEA results, SE/TE sequences
├── functional_annotation/   GO enrichment near SEs (rGREAT)
├── crc_analysis/            core regulatory circuitry (CRC)
├── comparison/              shared and unique SEs, signal correlation (2+ samples)
└── pipeline_info/           run reports, parameters, software versions
```

## Pipeline overview

- [MultiQC report](#multiqc-report): all samples in one report
- [QC](#qc): alignment statistics, FRiP and fingerprint
- [Super-enhancers](#super-enhancers-rose2): ROSE2
- [Visualization](#visualization-deeptools): deepTools
- [Motif analysis](#motif-analysis): HOMER, FIMO and SEA
- [Functional annotation](#functional-annotation-rgreat): rGREAT
- [Core regulatory circuitry](#core-regulatory-circuitry-crc): CRC
- [Comparison](#comparison): Intervene and deepTools
- [Pipeline information](#pipeline-information)

### MultiQC report

<details markdown="1">
<summary>Output files</summary>

- `multiqc/`
  - `multiqc_report.html`: the report; open it in a web browser.
  - `multiqc_data/`: the values behind every table and plot (text and JSON).
  - `multiqc_plots/`: every plot as PNG, SVG and PDF.

</details>

The report answers five questions for all samples at once. Every section shows all samples in one table or plot (it does not grow with one plot per sample) and names the folder with the per-sample files; the links work when the report is opened from the results folder.

| Section                       | Shows                                                                                                                                                                                                                                               |
| ----------------------------- | --------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| General Statistics            | One row per sample: QC verdict, condition, reads, % mapped (and % properly paired, % duplicates when they apply), peaks, FRiP, read enrichment, SEs, share of signal in SEs, top SE gene, CRC network density. More columns via "Configure columns" |
| Read enrichment (fingerprint) | deepTools plotFingerprint, one line per sample                                                                                                                                                                                                      |
| Super-enhancers               | Enhancer ranking (ROSE2's hockey-stick, all samples; signal divided by each sample's SE cut-off, so each line crosses 1 at its SE count), the first 10 distinct genes by SE rank, SE length, mean signal along SEs and TEs                          |
| Motif enrichment              | Heatmaps of the union of each sample's top motifs: HOMER known motifs (repeats masked) and SEA                                                                                                                                                      |
| Functional annotation (GO)    | Heatmap of each sample's top GO biological processes that pass GREAT's default filter                                                                                                                                                               |
| Core regulatory circuitry     | One row per sample (candidate TFs, links, density, cliques exported, core TFs) and a heatmap of each TF's fraction of all the cliques CRC found                                                                                                     |
| Sample comparison             | For the samples in the comparison step: SEs shared with another sample or unique to one (any overlap, as in Intervene's Venn and UpSet plots), and the signal correlation at the union of their SEs                                                 |
| Methods, versions, summary    | Methods text with the citations of the tools that ran; software versions of each process; the parameters that differ from the defaults                                                                                                              |

**QC verdict.** `pass`, or what needs a look:

- `fail`: no reads, FRiP below 1% (ENCODE guideline, Landt _et al._ 2012), or no SEs.
- `warn`: under 80% of primary alignments mapped, or a CRC network denser than 90%. Above 90%, almost every TF links to every other one, so the cliques do not single out a core. This often happens when motifs are scanned in unmasked sequence, or when one SE covers a whole gene cluster (e.g. HOXA).

Change the thresholds and list sizes with `ext.args` of `MULTIQC_CUSTOM_CONTENT` in a custom config, for example:

```groovy
process {
    withName: 'MULTIQC_CUSTOM_CONTENT' {
        ext.args = '--min_frip 5 --min_mapped 70 --max_crc_density 95 --top_n 15 --max_heatmap_rows 40'
    }
}
```

### QC

<details markdown="1">
<summary>Output files</summary>

- `qc/flagstat/<sample>.flagstat`: alignment statistics (samtools flagstat).
- `qc/frip/<sample>.frip.txt`: primary mapped reads, reads overlapping a peak (each read counted once) and the number of peaks. FRiP = `reads_in_peaks / reads`. Reads are mapped primary alignments (`samtools view -F 0x904`): each mate of a pair counts, and duplicates and QC-failed reads are not removed.
- `qc/fingerprint/`: deepTools plotFingerprint of each ChIP BAM.
  - `<sample>.plotFingerprint.pdf`: the plot.
  - `<sample>.plotFingerprint.raw.txt`: read counts in 500,000 random bins (shown in the report).
  - `<sample>.plotFingerprint.qcmetrics.txt`: summary metrics; the synthetic JS distance is the "Enrichment" column of General Statistics.

</details>

### Super-enhancers (ROSE2)

<details markdown="1">
<summary>Output files</summary>

- `rose2/<sample>/` (files are named after the peak file)
  - `*_AllStitched.table.txt`: every stitched region with its signal (and the control's), rank and `isSuper`; the header gives the SE cut-off.
  - `*_SuperStitched.table.txt`: the super-enhancers only.
  - `*_REGION_TO_GENE.txt`, `*_GENE_TO_REGION.txt`, `*.table_withGENES.txt`: overlapping, proximal and closest genes of each region, and the regions near each gene.
  - `*_Plot_points.png`: ROSE2's hockey-stick plot.
  - `<sample>.peak_names.tsv`: only if some peaks in the samplesheet peak file had no name or a repeated one (ROSE2 merges such peaks). All peaks were then renamed `peak_<n>` in file order; the table gives each peak's line, original name and new name.
- `rose2/beds/`
  - `<sample>_SEs.bed`, `<sample>_TEs.bed`: super-enhancers and typical enhancers.
  - `<sample>_SEs_constituents.bed`, `<sample>_TEs_constituents.bed`: the peaks inside them.

</details>

### Visualization (deepTools)

<details markdown="1">
<summary>Output files</summary>

- `visualization/bigwigs/<sample>.bigWig`: signal track, CPM-normalised, 10 bp bins.
- `visualization/matrices/`: computeMatrix output over the SEs and TEs (scaled to 5 kb, with 3 kb either side).
- `visualization/profiles/`: plotProfile PDF and values (`.tab`, drawn in the report).
- `visualization/heatmaps/`: plotHeatmap PDF and values.

</details>

### Motif analysis

<details markdown="1">
<summary>Output files</summary>

- `motif_analysis/homer/super_enhancers/<sample>/` and `typical_enhancers/<sample>/`: HOMER findMotifsGenome.pl on the constituent peaks (repeats masked). `knownResults.txt` (known motifs, shown in the report), `homerResults.html` (de novo motifs).
- `motif_analysis/homer/annotations/<sample>.annotatePeaks.txt`: HOMER annotation of the SEs.
- `motif_analysis/sea/{super,typical}_enhancers/<sample>_sea/`: SEA enrichment (`sea.tsv`, shown in the report; `sea.html`, `sites.tsv`, `sequences.tsv`).
- `motif_analysis/fimo/{super,typical}_enhancers/<sample>_fimo/`: FIMO motif sites (`fimo.tsv`, `fimo.gff`).
- `motif_analysis/fasta/{super,typical}_enhancers/<sample>.fa`: sequences scanned by SEA and FIMO (repeats in lower case).

</details>

SEA and FIMO scan repeats as normal sequence, so Alu-like motifs (e.g. ZNF460, ZNF135) can rank high; HOMER masks repeats.

### Functional annotation (rGREAT)

<details markdown="1">
<summary>Output files</summary>

- `functional_annotation/rgreat/<sample>/`
  - `<sample>_great_enrichment.tsv`: GO biological processes with binomial and hypergeometric statistics (all tested terms).
  - `<sample>_great_volcano.pdf`: volcano plot.

</details>

### Core regulatory circuitry (CRC)

CRC checks the super-enhancer assignments against the ROSE2 calls for each sample. If ROSE2 called no super-enhancers and the mapping table contains only its header, CRC logs a warning and omits that sample from its outputs. An empty file, invalid header or disagreement between the tables stops the run.

<details markdown="1">
<summary>Output files</summary>

- `crc_analysis/<sample>_SE_REGION_TO_GENE_symbols.txt`: ROSE2's SE gene table with gene symbols (the CRC input).
- `crc_analysis/<sample>/`
  - `*_CLIQUE_SCORES_DEGREE.txt`: the top-scoring TF cliques (at most 100) and their scores.
  - `*_ENRICHED_CLIQUE_FACTORS.txt`: fraction of all the cliques CRC found that contain each TF (not only the exported top-scoring cliques).
  - `*_DEGREE_TABLE.txt`, `*_EDGE_LIST.txt`, `*_NODELIST.txt`, `*_ADJ_LIST.txt`, `*.ntx`: the TF network.
  - `*_GENE_TABLE.txt`, `*_GENE_TF_TABLE.txt`, `*_ENHANCER_TABLE.txt`, `*_ENHANCER_TF_TABLE.txt`, `*_GENE_SUMMARY.txt`: SE genes and TFs.
  - `motif_beds/`, `FIMO/`: the motif sites behind each link.

</details>

### Comparison

<details markdown="1">
<summary>Output files</summary>

- `comparison/individual_samples/all_samples/`: Intervene on the samples' SEs: Venn and UpSet plots, pairwise Jaccard heatmap and matrix, UpSet counts.
- `comparison/merged_conditions/condition_comparison/`: the same, per condition.
- `comparison/merged_beds/`: union of all samples' SEs (`all_ses_union_merged.bed`) and TEs, and per-condition unions.
- `comparison/deeptools/`: signal at the union SEs (`*.bigwigSummary.npz`), correlation (`*.plotCorrelation.pdf`, `*.mat.tab`), profile and matrix across samples.

</details>

### Pipeline information

<details markdown="1">
<summary>Output files</summary>

- `pipeline_info/`
  - Reports generated by Nextflow: `execution_report_*.html`, `execution_timeline_*.html`, `execution_trace_*.txt` and `pipeline_dag_*.html`.
  - Parameters used by the run: `params_*.json`.
  - Software versions of every process: `nf_core_enhancerflow_software_mqc_versions.yml`.

</details>

[Nextflow](https://www.nextflow.io/docs/latest/tracing.html) reports how the run went: command, run times and resource use of every task.
