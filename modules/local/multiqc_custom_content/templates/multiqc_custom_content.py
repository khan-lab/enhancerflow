#!/usr/bin/env python3
"""EnhancerFlow sections for the MultiQC report.

Writes MultiQC custom-content files (*_mqc.json) from the pipeline outputs:
- one General Statistics block: one row per sample with QC and key results,
  and a pass/warn/fail verdict;
- one cross-sample view per analysis (super-enhancers, motifs, GO terms,
  core regulatory circuits, sample comparison), so the report stays the same
  size however many samples there are. Each section names the results folder
  that holds the per-sample files.

Inputs (staged by MULTIQC_CUSTOM_CONTENT):
- samples.jsonl: one JSON object per sample (id, condition, timepoint);
- inputs/f1/, inputs/f2/, ...: one pipeline output each (inputs/f/ if there is
  only one), described in the same order by MANIFEST as [sample, kind] pairs
  (sample "all" for run-wide files such as the correlation matrix).

Rendered as a Nextflow template, so no dollar signs or backslashes are used below
(tabs and newlines come from chr()).
"""
import json
import math
import os
import platform
import statistics
import sys
from bisect import bisect_left
from collections import Counter

TAB = chr(9)
NL = chr(10)
LN10 = math.log(10)

# Filled in by Nextflow
PROCESS = "${task.process}"
MANIFEST = json.loads('''${manifest}''')
EXT_ARGS = "${task.ext.args}"

# QC thresholds and list sizes; override with ext.args, e.g. '--min_frip 5 --top_n 15'
SETTINGS = {
    "min_frip": 1.0,  # % reads in peaks; ENCODE guideline (Landt et al. 2012): FRiP > 1%
    "min_mapped": 80.0,  # % of primary alignments that are mapped
    "max_crc_density": 90.0,  # % of possible TF-TF links present in the CRC network
    "top_n": 10,  # motifs, GO terms, TFs and genes listed per sample
    "max_heatmap_rows": 40,  # cap on rows in the cross-sample heatmaps
}

# Where the per-sample files are, relative to the results folder (default publish paths)
RESULTS = {
    "qc": ["qc/flagstat/", "qc/frip/", "qc/fingerprint/"],
    "rose2": ["rose2/SAMPLE/", "rose2/beds/"],
    "profile": ["visualization/profiles/", "visualization/heatmaps/"],
    "homer": ["motif_analysis/homer/super_enhancers/SAMPLE/"],
    "sea": ["motif_analysis/sea/super_enhancers/SAMPLE_sea/", "motif_analysis/fimo/"],
    "great": ["functional_annotation/rgreat/SAMPLE/"],
    "crc": ["crc_analysis/SAMPLE/"],
    "overlap": ["comparison/individual_samples/"],
    "correlation": ["comparison/deeptools/", "comparison/merged_beds/"],
}

SEP = " · "  # list separator in tables (MultiQC turns commas in table cells into spaces)
SAMPLE_COLOURS = [
    "#1f4e79", "#c0504d", "#4f9a3a", "#8064a2", "#f39c12",
    "#2a9d8f", "#7f7f7f", "#b5651d", "#d81b60", "#17becf",
]
HEAT_BLUE = [[0, "#ffffff"], [0.1, "#dce6f2"], [0.3, "#9db7d8"], [0.6, "#4a73a8"], [1, "#1b2f4f"]]
HEAT_DIVERGING = [[0, "#2166ac"], [0.25, "#92c5de"], [0.5, "#f7f7f7"], [0.75, "#f4a582"], [1, "#b2182b"]]


def parse_ext_args(text):
    tokens = [] if text in ("", "null") else text.split()
    for i, token in enumerate(tokens):
        key = token.lstrip("-")
        if token.startswith("--") and key in SETTINGS and i + 1 < len(tokens):
            SETTINGS[key] = type(SETTINGS[key])(float(tokens[i + 1]))


def files_note(key):
    """'Files: rose2/<sample>/ ...' with each folder linked from the report folder."""
    links = []
    for path in RESULTS[key]:
        shown = path.replace("SAMPLE", "&lt;sample&gt;")
        top = path.split("SAMPLE")[0]
        top = top[: top.rfind("/") + 1]
        links.append(f'<a href="../{top}"><code>{shown}</code></a>')
        # MultiQC sits in <results>/multiqc/, so ../ is the results folder
    return " <em>Files:</em> " + ", ".join(links)


def read_rows(path, comment="#"):
    with open(path) as fh:
        for line in fh:
            line = line.rstrip(NL).rstrip(chr(13))
            if line and not line.startswith(comment):
                yield line.split(TAB)


def as_float(text, default=None):
    try:
        return float(text)
    except (TypeError, ValueError):
        return default


PARENTS = {
    "enhancerflow_superenhancers": (
        "Super-enhancers",
        "Super-enhancers (SEs) called by ROSE2: stitched enhancer regions ranked by signal (minus the "
        "control); the regions above the inflection point of that curve are SEs, the rest are typical "
        "enhancers (TEs). SE counts, signal share and the top SE gene per sample are in General Statistics.",
    ),
    "enhancerflow_motifs": (
        "Motif enrichment in super-enhancers",
        "Known transcription factor motifs enriched in the peaks that make up the super-enhancers. Rows are "
        "the union of each sample's top motifs, so shared and sample-specific motifs are easy to see.",
    ),
    "enhancerflow_functional": (
        "Functional annotation (GO)",
        "Gene Ontology biological processes enriched near super-enhancers (rGREAT, GREAT's region-gene rule).",
    ),
    "enhancerflow_crc": (
        "Core regulatory circuitry (CRC)",
        "CRC (Saint-Andre et al. 2016) links the transcription factors that have a super-enhancer to each "
        "other when a TF's motif is found in another TF's SE; the most interconnected groups (cliques) form "
        "the candidate core regulatory circuit.",
    ),
    "enhancerflow_comparison": (
        "Sample comparison",
        "How the samples' super-enhancers and signal compare (shown when there are at least 2 samples).",
    ),
}


def write_mqc(name, content):
    parent = content.get("parent_id")
    if parent in PARENTS:
        content["parent_name"], content["parent_description"] = PARENTS[parent]
    with open(name + "_mqc.json", "w") as out:
        json.dump(content, out, indent=1)


# -------------------------------------------------------------------- inputs
parse_ext_args(EXT_ARGS)
TOP_N = int(SETTINGS["top_n"])

SAMPLES = {}
with open("samples.jsonl") as fh:
    for line in fh:
        if line.strip():
            meta = json.loads(line)
            SAMPLES[meta["id"]] = meta
ORDER = sorted(SAMPLES)

FILES = {}
for index, (sample, kind) in enumerate(MANIFEST, start=1):
    if (sample, kind) in FILES:
        sys.exit(f"ERROR: more than one report input for sample {sample!r} and kind {kind!r}")
    folder = "inputs/f" if len(MANIFEST) == 1 else f"inputs/f{index}"
    entries = os.listdir(folder)
    FILES[(sample, kind)] = os.path.join(folder, entries[0])


def files_of(kind):
    """{sample: path} for one kind of input, in sample order."""
    return {s: FILES[(s, kind)] for s in ORDER if (s, kind) in FILES}


def find_in_dir(folder, suffix):
    for name in sorted(os.listdir(folder)):
        if name.endswith(suffix):
            return os.path.join(folder, name)
    return None


STATS = {s: {} for s in ORDER}  # General Statistics values per sample
NO_READS = set()  # samples whose BAM has no primary alignments (flagstat or FRiP)

# ------------------------------------------------------------------- 1. QC


def parse_flagstat(path):
    counts = {}
    with open(path) as fh:
        for line in fh:
            parts = line.split(" + ", 1)
            if len(parts) != 2 or not parts[0].strip().isdigit():
                continue
            label = parts[1].split(" ", 1)[1] if " " in parts[1] else ""
            counts.setdefault(label.split(" (")[0].strip(), int(parts[0]))
    return counts


for s, path in files_of("flagstat").items():
    c = parse_flagstat(path)
    primary = c.get("primary", c.get("in total", 0))
    mapped = c.get("primary mapped", c.get("mapped", 0))
    STATS[s]["reads_m"] = round(primary / 1e6, 2)
    if primary:
        STATS[s]["mapped_pct"] = 100.0 * mapped / primary  # not rounded: compared with min_mapped
    else:
        NO_READS.add(s)
    paired = c.get("paired in sequencing", 0)
    if paired:
        STATS[s]["paired_pct"] = round(100.0 * c.get("properly paired", 0) / paired, 2)
    duplicates = c.get("primary duplicates", c.get("duplicates", 0))
    if duplicates and primary:
        STATS[s]["dup_pct"] = round(100.0 * duplicates / primary, 2)

for s, path in files_of("frip").items():
    rows = list(read_rows(path))
    col = {name: i for i, name in enumerate(rows[0])}
    f = rows[1]
    reads = int(f[col["reads"]])
    STATS[s]["peaks"] = int(f[col["peaks"]])
    if reads:
        STATS[s]["frip_pct"] = 100.0 * int(f[col["reads_in_peaks"]]) / reads  # not rounded: compared with min_frip
    else:
        NO_READS.add(s)

for s, path in files_of("fingerprint").items():
    rows = list(read_rows(path))
    col = {name: i for i, name in enumerate(rows[0])}
    jsd = as_float(rows[1][col["Synthetic JS Distance"]]) if "Synthetic JS Distance" in col else None
    if jsd is not None:
        STATS[s]["jsd"] = round(jsd, 3)

# -------------------------------------------------------- 2. super-enhancers


def parse_rose2_table(path):
    """ROSE2 AllStitched table: cut-off, and per region (signal, length, isSuper).

    The signal is the ranking signal ROSE2 uses: sample minus control when a
    control BAM was given.
    """
    cutoff, header, regions = None, None, []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip(NL).rstrip(chr(13))
            if line.startswith("#"):
                if "cutoff of" in line:
                    cutoff = as_float(line.split("cutoff of")[1].split()[0])
                continue
            f = line.split(TAB)
            if header is None:
                header = f
                i_size = header.index("CONSTITUENT_SIZE")
                i_rank = header.index("stitchedPeakRank") if "stitchedPeakRank" in header else header.index("enhancerRank")
                i_super = header.index("isSuper")
                signal_cols = list(range(i_size + 1, i_rank))
                continue
            signal = float(f[signal_cols[0]])
            if len(signal_cols) > 1:
                signal -= float(f[signal_cols[1]])
            regions.append((signal, int(f[3]) - int(f[2]), f[i_super] == "1"))
    return cutoff, regions


def log_spaced_ranks(n, dense=100, factor=1.03, extra=()):
    """Ranks 1..dense, then about 3% apart up to n (even spacing on a log axis), plus the ranks in extra."""
    ranks, r = list(range(1, min(n, dense) + 1)), float(dense)
    while r * factor < n:
        r *= factor
        if int(r) > ranks[-1]:
            ranks.append(int(r))
    if ranks[-1] != n:
        ranks.append(n)
    return sorted(set(ranks) | {x for x in extra if 1 <= x <= n})


ranking, se_lengths = {}, {}
for s, path in files_of("rose2_table").items():
    cutoff, regions = parse_rose2_table(path)
    if not regions:
        STATS[s]["n_se"] = 0  # a ROSE2 table without stitched regions: no SEs
        continue
    n_se = sum(1 for r in regions if r[2])
    positive = sum(max(r[0], 0) for r in regions)
    se_signal = sum(max(r[0], 0) for r in regions if r[2])
    STATS[s]["n_se"] = n_se
    STATS[s]["n_te"] = len(regions) - n_se
    STATS[s]["se_region_pct"] = round(100.0 * n_se / len(regions), 2)
    if positive:
        STATS[s]["se_signal_pct"] = round(100.0 * se_signal / positive, 1)
    lengths = [r[1] / 1000.0 for r in regions if r[2]]
    if lengths:
        STATS[s]["se_median_kb"] = round(statistics.median(lengths), 1)
        se_lengths[s] = [round(x, 2) for x in lengths]
    if cutoff:
        STATS[s]["se_cutoff"] = round(cutoff, 1)
        signals = sorted((max(r[0], 0) for r in regions), reverse=True)
        # rank 1 = strongest region; ~250 points per sample, evenly spread on the log axis,
        # plus the last SE and the first TE so the line crosses the cut-off where it should
        ranks = log_spaced_ranks(len(signals), extra=(n_se, n_se + 1))
        ranking[s] = [[rank, round(signals[rank - 1] / cutoff, 3)] for rank in ranks]

if ranking:
    write_mqc("enhancerflow_se_ranking", {
        "id": "enhancerflow_se_ranking",
        "parent_id": "enhancerflow_superenhancers",
        "section_name": "Enhancer ranking",
        "description": (
            "ROSE2's hockey-stick for all samples in one plot, strongest region first. Each line is one "
            "sample's stitched regions ranked by signal, divided by that sample's SE cut-off: the regions "
            "above the dashed line at 1 are its SEs, so each line crosses it at the sample's SE count. "
            "Rank is on a log scale; switch the signal to log with the button." + files_note("rose2")
        ),
        "plot_type": "linegraph",
        "pconfig": {
            "id": "enhancerflow_se_ranking_plot",
            "title": "EnhancerFlow: enhancer ranking",
            "xlab": "Stitched region rank (1 = strongest, log scale)",
            "ylab": "Signal / SE cut-off",
            "xlog": True,
            "ymin": 0,
            "showlegend": True,
            "logswitch": True,
            "smooth_points": None,
            "colors": {s: SAMPLE_COLOURS[i % len(SAMPLE_COLOURS)] for i, s in enumerate(ORDER)},
            "y_lines": [{"value": 1, "color": "#d9534f", "dash": "dash", "width": 1, "label": "SE cut-off"}],
        },
        "data": ranking,
    })

if se_lengths:
    write_mqc("enhancerflow_se_length", {
        "id": "enhancerflow_se_length",
        "parent_id": "enhancerflow_superenhancers",
        "section_name": "SE length",
        "description": "Length of each super-enhancer (stitched region), one box per sample." + files_note("rose2"),
        "plot_type": "box",
        "pconfig": {
            "id": "enhancerflow_se_length_plot",
            "title": "EnhancerFlow: super-enhancer length",
            "xlab": "Length (kb)",
        },
        "data": se_lengths,
    })


def refseq_symbols(path):
    symbols = {}
    rows = read_rows(path)
    header = next(rows, [])
    if "GENE_NAME" in header and "REFSEQ_ID" in header:
        i_name, i_id = header.index("GENE_NAME"), header.index("REFSEQ_ID")
        for f in rows:
            symbols.setdefault(f[i_id], f[i_name])
    return symbols


def top_se_genes(region_to_gene, symbols, n):
    """First n distinct genes by SE rank: for each SE, strongest first, its closest gene (or, if it
    has none, its first proximal or overlapping gene); a gene already listed is skipped
    (ROSE2 REGION_TO_GENE + GENE_TO_REGION)."""
    rows = read_rows(region_to_gene)
    header = next(rows)
    col = {name: i for i, name in enumerate(header)}
    i_rank = col.get("stitchedPeakRank", col.get("enhancerRank"))
    ranked = sorted(rows, key=lambda f: int(float(f[i_rank])))
    genes = []
    for f in ranked:
        ids = [g for g in [f[col["CLOSEST_GENE"]]] + f[col["PROXIMAL_GENES"]].split(",") + f[col["OVERLAP_GENES"]].split(",") if g]
        if not ids:
            continue
        gene = symbols.get(ids[0], ids[0])
        if gene not in genes:
            genes.append(gene)
        if len(genes) == n:
            break
    return genes


gene_rows = {}
for s, path in files_of("rose2_region_to_gene").items():
    symbols = {}
    for kind in ("rose2_with_genes", "rose2_gene_to_region"):
        if (s, kind) in FILES:
            symbols.update(refseq_symbols(FILES[(s, kind)]))
    genes = top_se_genes(path, symbols, TOP_N)
    if genes:
        STATS[s]["top_se_gene"] = genes[0]
        gene_rows[s] = {"genes": SEP.join(genes)}

if gene_rows:
    write_mqc("enhancerflow_se_genes", {
        "id": "enhancerflow_se_genes",
        "parent_id": "enhancerflow_superenhancers",
        "section_name": "Top SE genes",
        "description": (
            f"First {TOP_N} distinct genes near each sample's super-enhancers, in SE rank order: for each "
            "SE, strongest first, its closest gene (or, if none, its first proximal or overlapping gene); a "
            "gene already listed is skipped, so the list can span more than "
            f"{TOP_N} SEs (ROSE2 gene mapping; RefSeq IDs shown as gene symbols)." + files_note("rose2")
        ),
        "plot_type": "table",
        "pconfig": {"id": "enhancerflow_se_genes_table", "title": "EnhancerFlow: top super-enhancer genes", "col1_header": "Sample", "no_violin": True},
        "headers": {"genes": {"title": f"First {TOP_N} distinct genes by SE rank", "scale": False}},
        "data": gene_rows,
    })


def parse_profile(path):
    """deepTools plotProfile table: {region set: [(kb, signal), ...]} and the body length."""
    labels, series = [], {}
    for f in read_rows(path):
        if f[0] == "bin labels":
            labels = [(i + 1, x) for i, x in enumerate(f[2:]) if x]
        elif f[0] != "bins" and len(f) > 2:
            values = [as_float(x) for x in f[2:]]
            region = f[1].replace(".bed", "").split("_")[-1]
            series[region] = values
    if len(labels) != 4:
        return {}, None
    (_, up_label), (b_start, _), (b_end, _), (_, _) = labels
    up_kb = abs(as_float(up_label.lower().replace("kb", ""), 0.0))
    bin_kb = up_kb / b_start if b_start else 0.01
    curves = {}
    for region, values in series.items():
        pts = [((i + 0.5 - b_start) * bin_kb, v) for i, v in enumerate(values) if v is not None]
        curves[region] = pts[::4] + [pts[-1]]
    return curves, (b_end - b_start) * bin_kb


profiles, dashes, colours, body_kb = {}, {}, {}, None
for s, path in files_of("profile").items():
    curves, body = parse_profile(path)
    body_kb = body or body_kb
    for region, pts in sorted(curves.items()):
        name = f"{s} ({region})"
        profiles[name] = [[round(x, 3), round(y, 4)] for x, y in pts]
        colours[name] = SAMPLE_COLOURS[ORDER.index(s) % len(SAMPLE_COLOURS)]
        if region != "SEs":
            dashes[name] = "dash"

if profiles:
    write_mqc("enhancerflow_se_profile", {
        "id": "enhancerflow_se_profile",
        "parent_id": "enhancerflow_superenhancers",
        "section_name": "Signal at SEs and TEs",
        "description": (
            "Mean signal per base (CPM) along SEs (solid) and TEs (dashed), each region scaled to the "
            "same length, with 3 kb either side. This is signal density, not total signal: SEs are much "
            "longer and include gaps between their peaks, so their total signal is far higher even where "
            "the lines are close." + files_note("profile")
        ),
        "plot_type": "linegraph",
        "pconfig": {
            "id": "enhancerflow_se_profile_plot",
            "title": "EnhancerFlow: signal at SEs and TEs",
            "xlab": "Distance from region start (kb; region body scaled)",
            "ylab": "Mean signal (CPM)",
            "showlegend": True,
            "smooth_points": None,
            "colors": colours,
            "dash_styles": dashes,
            "x_lines": [
                {"value": 0, "color": "#999999", "dash": "dot", "width": 1, "label": "start"},
                {"value": round(body_kb or 0, 3), "color": "#999999", "dash": "dot", "width": 1, "label": "end"},
            ],
        },
        "data": profiles,
    })

# ------------------------------------------------------------------- 3. motifs


def top_items(per_sample, n):
    """Each sample's top-n items, strongest first."""
    return {s: [name for name, _ in sorted(items.items(), key=lambda kv: -kv[1])[:n]] for s, items in per_sample.items()}


def heatmap_rows(per_sample, n, max_rows):
    """Union of each sample's top-n items, at most max_rows: the samples take turns (every
    sample's best item, then every sample's second best, ...), so no sample is left out.
    Rows are grouped by the sample where each is strongest (in sample order), strongest
    first within a group."""
    samples = [s for s in ORDER if s in per_sample]
    top = top_items(per_sample, n)
    chosen = []
    for depth in range(n):
        for s in samples:
            if len(chosen) < max_rows and depth < len(top[s]) and top[s][depth] not in chosen:
                chosen.append(top[s][depth])

    def key(name):
        values = [per_sample[s].get(name) or 0.0 for s in samples]
        best = max(values)
        return (values.index(best), -best, name)

    return sorted(chosen, key=key)


def row_labels(rows, labels, width=60):
    """Display label per row: the label, shortened to width. Rows whose short labels are the
    same are shown in full, and rows whose full labels are the same get their key (GO ID)."""
    full = {r: labels.get(r, r) for r in rows}
    short = {r: t if len(t) <= width else t[: width - 3] + "..." for r, t in full.items()}
    count = Counter(short.values())
    shown = {r: full[r] if count[short[r]] > 1 else short[r] for r in rows}
    count = Counter(shown.values())
    return [f"{shown[r]} ({r})" if count[shown[r]] > 1 else shown[r] for r in rows]


def write_heatmap(name, parent, section, description, ylab, zlab, per_sample, cap, labels=None):
    samples = [s for s in ORDER if s in per_sample]
    max_rows = int(SETTINGS["max_heatmap_rows"])
    rows = heatmap_rows(per_sample, TOP_N, max_rows)
    if not rows:
        return
    union = {item for items in top_items(per_sample, TOP_N).values() for item in items}
    if len(union) > len(rows):
        description += (
            f" Showing {len(rows)} of the {len(union)} rows (cap: {max_rows}, set with --max_heatmap_rows in "
            "ext.args): the samples take turns, best first, so every sample keeps its strongest rows."
        )
    content = {
        "id": name,
        "parent_id": parent,
        "section_name": section,
        "description": description,
        "plot_type": "heatmap",
        "xcats": samples,
        "ycats": row_labels(rows, labels or {}),
        "data": [[None if per_sample[s].get(r) is None else round(per_sample[s][r], 2) for s in samples] for r in rows],
        "pconfig": {
            "id": name + "_plot",
            "title": "EnhancerFlow: " + section,
            "xlab": "Sample",
            "ylab": ylab,
            "zlab": zlab,
            "min": 0,
            "max": cap,
            "xcats_samples": True,
            "ycats_samples": False,
            "square": False,
            "colstops": HEAT_BLUE,
            "tt_decimals": 1,
        },
    }
    write_mqc(name, content)


homer = {}
for s, folder in files_of("homer").items():
    known = os.path.join(folder, "knownResults.txt")
    if not os.path.exists(known):
        continue
    rows = read_rows(known)
    next(rows)
    homer[s] = {}
    for f in rows:
        motif = f[0].split("/")[0].replace("(", " (")
        value = -as_float(f[3], 0.0) / LN10  # HOMER writes the natural log of the p-value
        homer[s][motif] = max(homer[s].get(motif, 0.0), value)

if homer:
    write_heatmap(
        "enhancerflow_homer", "enhancerflow_motifs", "HOMER known motifs",
        f"Each sample's top {TOP_N} known motifs (HOMER findMotifsGenome.pl on SE constituent peaks, "
        "repeats masked), shown for every sample. Colour: -log10(p-value), saturating at 50; "
        "the number is the value." + files_note("homer"),
        "Motif", "-log10(p)", homer, 50,
    )

sea = {}
for s, path in files_of("sea").items():
    rows = read_rows(path)
    header = next(rows, [])
    if "LOG_QVALUE" not in header:
        continue
    col = {name: i for i, name in enumerate(header)}
    sea[s] = {}
    for f in rows:
        if len(f) < len(header):
            continue
        label = f"{f[col['ALT_ID']]} ({f[col['ID']]})" if f[col["ALT_ID"]] else f[col["ID"]]
        sea[s][label] = -as_float(f[col["LOG_QVALUE"]], 0.0) / LN10

if sea:
    write_heatmap(
        "enhancerflow_sea", "enhancerflow_motifs", "SEA motifs (MEME suite)",
        f"Each sample's top {TOP_N} motifs from SEA on the SE constituent sequences against shuffled "
        "sequences. Colour: -log10(q-value), saturating at 50. Note: SEA scans repeats as normal "
        "DNA, so Alu-like motifs (e.g. ZNF460, ZNF135) can rank high; HOMER above "
        "masks repeats." + files_note("sea"),
        "Motif", "-log10(q)", sea, 50,
    )

# -------------------------------------------------------- 4. functional (GO)
great, great_terms = {}, {}
for s, path in files_of("great").items():
    rows = read_rows(path)
    header = next(rows, [])
    col = {name: i for i, name in enumerate(header)}
    # both tests are needed for GREAT's filter, so a table without the hypergeometric FDR is not used
    if not {"description", "fold_enrichment", "p_adjust", "p_adjust_hyper"} <= set(col):
        continue
    great[s] = {}
    for f in rows:
        fdr = as_float(f[col["p_adjust"]])
        fdr_hyper = as_float(f[col["p_adjust_hyper"]])
        fold = as_float(f[col["fold_enrichment"]], 0.0)
        if fdr is None or fdr_hyper is None or not (math.isfinite(fdr) and math.isfinite(fdr_hyper)):
            continue
        # GREAT's default filter: significant by both tests, region fold enrichment >= 2
        if fdr <= 0.05 and fdr_hyper <= 0.05 and fold >= 2:
            term = f[col["description"]]
            key = f[col["id"]] if "id" in col and f[col["id"]] else term  # GO ID when present
            great[s][key] = -math.log10(max(fdr, 1e-300))
            great_terms[key] = term

if great:
    write_heatmap(
        "enhancerflow_great", "enhancerflow_functional",
        "GO biological processes (rGREAT)",
        f"Each sample's top {TOP_N} GO biological processes near its super-enhancers. Only terms that "
        "pass GREAT's default filter are shown (binomial and hypergeometric FDR <= 0.05, region "
        "fold enrichment >= 2), which removes broad terms such as 'cellular process'. Colour: "
        "-log10(binomial FDR); blank = term does not pass the filter in that sample." + files_note("great"),
        "GO term", "-log10(FDR)", great, 20, labels=great_terms,
    )

# ----------------------------------------------------------------- 5. CRC


def parse_crc(folder):
    nodes_file = find_in_dir(folder, "_NODELIST.txt")
    edges_file = find_in_dir(folder, "_EDGE_LIST.txt")
    if not nodes_file or not edges_file:
        return None
    nodes = [f[0] for f in read_rows(nodes_file)]
    edges = set()
    for f in read_rows(edges_file):
        if len(f) >= 2 and f[0] != "From" and f[0] != f[1]:
            edges.add((f[0], f[1]))
    # ENRICHED_CLIQUE_FACTORS: for each TF, the fraction of all cliques CRC found that contain it;
    # CLIQUE_SCORES_DEGREE: the cliques CRC exports (the top-scoring ones, at most 100)
    fractions = {}
    factors_file = find_in_dir(folder, "_ENRICHED_CLIQUE_FACTORS.txt")
    if factors_file:
        for f in read_rows(factors_file):
            fractions[f[0]] = as_float(f[1], 0.0)
    cliques, best = 0, None
    scores_file = find_in_dir(folder, "_CLIQUE_SCORES_DEGREE.txt")
    if scores_file:
        for f in read_rows(scores_file):
            cliques += 1
            best = as_float(f[-1]) if best is None else best
    possible = len(nodes) * (len(nodes) - 1)
    return {
        "nodes": len(nodes),
        "edges": len(edges),
        "density": 100.0 * len(edges) / possible if possible else None,  # not rounded: compared with max_crc_density
        "cliques": cliques,
        "best": round(best, 2) if best is not None else None,
        "fractions": fractions,
    }


crc_rows, crc_tfs = {}, {}
for s, folder in files_of("crc").items():
    crc = parse_crc(folder)
    if not crc:
        continue
    ranked = sorted(crc["fractions"].items(), key=lambda kv: (-kv[1], kv[0]))
    core = [tf for tf, x in ranked if x == 1.0]  # in every clique
    shown = SEP.join(core) if core else SEP.join(f"{tf} ({x:.2f})" for tf, x in ranked[:5])
    crc_rows[s] = {
        "nodes": crc["nodes"],
        "edges": crc["edges"],
        "density": crc["density"],
        "cliques": crc["cliques"],
        "best": crc["best"],
        "core": shown or "none",
    }
    crc_tfs[s] = dict(ranked)
    if crc["density"] is not None:
        STATS[s]["crc_density"] = crc["density"]

if crc_rows:
    max_density = SETTINGS["max_crc_density"]
    write_mqc("enhancerflow_crc_summary", {
        "id": "enhancerflow_crc_summary",
        "parent_id": "enhancerflow_crc",
        "section_name": "Network summary",
        "description": (
            "One row per sample. Density = share of the possible TF-to-TF links that are present; "
            f"above {max_density:g}% (amber) almost every TF links to every other one, so the cliques "
            "do not single out a core (often the case when motifs are scanned in unmasked sequence or "
            "one SE covers a whole gene cluster, e.g. HOXA). Core TFs = TFs in every clique CRC found; if "
            "there are none, the 5 TFs in the most cliques, with the fraction of all cliques that contain "
            "them. CRC exports only the top-scoring cliques (at most 100), so these fractions can differ "
            "from counts in the exported clique table." + files_note("crc")
        ),
        "plot_type": "table",
        "pconfig": {"id": "enhancerflow_crc_summary_table", "title": "EnhancerFlow: CRC networks", "col1_header": "Sample", "no_violin": True},
        "headers": {
            "nodes": {"title": "Candidate TFs", "description": "TFs with a super-enhancer (network nodes)", "format": "{:,.0f}", "scale": "Blues"},
            "edges": {"title": "Links", "description": "TF-to-TF links, self-loops excluded", "format": "{:,.0f}", "scale": "Blues"},
            "density": {
                "title": "Density", "suffix": "%", "min": 0, "max": 100, "format": "{:,.1f}", "scale": "Reds",
                "description": "Links present / links possible",
                "cond_formatting_rules": {"warn": [{"gt": max_density}]},
            },
            "cliques": {"title": "Cliques exported", "description": "Cliques in CRC's clique score table (the top-scoring ones, at most 100)", "format": "{:,.0f}", "scale": False},
            "best": {"title": "Best clique score", "description": "Score of the highest-scoring clique", "format": "{:,.2f}", "scale": False},
            "core": {"title": "Core TFs", "description": "TFs in every clique CRC found (or the 5 in the most cliques, with the fraction)", "scale": False},
        },
        "data": crc_rows,
    })
    write_heatmap(
        "enhancerflow_crc_tfs", "enhancerflow_crc",
        "TFs in the most cliques",
        f"Each sample's top {TOP_N} TFs by the fraction of all qualifying cliques that contain them "
        "(1 = in every clique CRC found; CRC computes this over all cliques, not only the exported "
        "top-scoring ones). Blank = no factor score for that TF in that sample." + files_note("crc"),
        "TF", "Fraction of all qualifying cliques", crc_tfs, 1,
    )

# ---------------------------------------------------------- 6. comparison


def read_bed(path):
    by_chrom = {}
    for f in read_rows(path):
        if f[0].startswith(("track", "browser")) or len(f) < 3:
            continue
        by_chrom.setdefault(f[0], []).append((int(f[1]), int(f[2])))
    for intervals in by_chrom.values():
        intervals.sort()
    return by_chrom


def overlaps(a, others):
    """True if a overlaps (>= 1 bp) an interval in `others` (bedtools intersect -u)."""
    start, end = a
    need = 1
    for intervals, starts, max_len in others:
        i = bisect_left(starts, end)
        j = i - 1
        while j >= 0 and starts[j] > start - max_len:
            b_start, b_end = intervals[j]
            if min(end, b_end) - max(start, b_start) >= need:
                return True
            j -= 1
    return False


se_beds = {s: read_bed(p) for s, p in files_of("se_bed").items()}
if len(se_beds) >= 2:
    index = {}
    for s, bed in se_beds.items():
        for chrom, intervals in bed.items():
            index[(s, chrom)] = (intervals, [x[0] for x in intervals], max(e - b for b, e in intervals))
    overlap_data = {}
    for s, bed in se_beds.items():
        shared = unique = 0
        for chrom, intervals in bed.items():
            others = [index[(o, chrom)] for o in se_beds if o != s and (o, chrom) in index]
            for a in intervals:
                if overlaps(a, others):
                    shared += 1
                else:
                    unique += 1
        overlap_data[s] = {"shared": shared, "unique": unique}
    compared = ""
    if len(se_beds) < len(ORDER):
        compared = (
            f" Compared: the {len(se_beds)} of {len(ORDER)} samples that went into the comparison step."
        )
    intervene = ""
    if ("all", "intervene") in FILES:
        intervene = (
            " Intervene's Venn and UpSet plots, in the files, also count any overlap; its pairwise Jaccard "
            "heatmap counts only overlaps that cover the set fraction (--overlap_fraction) of both SEs."
            + files_note("overlap")
        )
    write_mqc("enhancerflow_overlap", {
        "id": "enhancerflow_overlap",
        "parent_id": "enhancerflow_comparison",
        "section_name": "Shared and unique super-enhancers",
        "description": (
            "For each sample, its SEs that overlap (any overlap, at least 1 bp) an SE of at least one "
            "other sample, and the SEs found only in that sample." + compared + intervene
        ),
        "plot_type": "bargraph",
        "categories": {
            "shared": {"name": "Shared with another sample", "color": "#4a73a8"},
            "unique": {"name": "Only in this sample", "color": "#f0ad4e"},
        },
        "pconfig": {"id": "enhancerflow_overlap_plot", "title": "EnhancerFlow: shared and unique SEs", "ylab": "Super-enhancers"},
        "data": overlap_data,
    })

for path in [FILES[("all", "correlation")]] if ("all", "correlation") in FILES else []:
    rows = [f for f in read_rows(path)]
    labels = [x.strip("'") for x in rows[0][1:]]
    matrix = {f[0].strip("'"): [as_float(x) for x in f[1:]] for f in rows[1:]}
    if len(labels) >= 2:
        write_mqc("enhancerflow_correlation", {
            "id": "enhancerflow_correlation",
            "parent_id": "enhancerflow_comparison",
            "section_name": "Signal correlation at SEs",
            "description": (
                "Pearson correlation of the samples' signal at the union of all samples' SEs "
                "(deepTools multiBigwigSummary + plotCorrelation)." + files_note("correlation")
            ),
            "plot_type": "heatmap",
            "xcats": labels,
            "ycats": labels,
            "data": [[round(v, 3) for v in matrix[label]] for label in labels],
            "pconfig": {
                "id": "enhancerflow_correlation_plot",
                "title": "EnhancerFlow: signal correlation at SEs",
                "zlab": "Pearson r",
                "min": -1,
                "max": 1,
                "colstops": HEAT_DIVERGING,
                "tt_decimals": 2,
            },
        })

# ---------------------------------------------------- 7. General Statistics
for s in ORDER:
    st, problems, failed = STATS[s], [], False
    if s in NO_READS:
        problems.append("no reads")
        failed = True
    if st.get("frip_pct") is not None and st["frip_pct"] < SETTINGS["min_frip"]:
        problems.append("low FRiP")
        failed = True
    if st.get("n_se") == 0:
        problems.append("no SEs")
        failed = True
    if st.get("mapped_pct") is not None and st["mapped_pct"] < SETTINGS["min_mapped"]:
        problems.append("low mapping")
    if st.get("crc_density") is not None and st["crc_density"] > SETTINGS["max_crc_density"]:
        problems.append("dense CRC")
    if st:
        st["qc"] = ("fail: " if failed else "warn: ") + "; ".join(problems) if problems else "pass"
    for key in ("condition", "timepoint"):
        if SAMPLES[s].get(key):
            st[key] = SAMPLES[s][key]

HEADERS = {
    "qc": {
        "title": "QC", "namespace": "EnhancerFlow", "scale": False, "placement": 900,
        "description": (
            f"pass, or what needs a look: fail = no reads, FRiP < {SETTINGS['min_frip']:g}% or no SEs; "
            f"warn = mapped < {SETTINGS['min_mapped']:g}% or CRC density > {SETTINGS['max_crc_density']:g}%"
        ),
        "cond_formatting_rules": {"pass": [{"s_eq": "pass"}], "warn": [{"s_contains": "warn"}], "fail": [{"s_contains": "fail"}]},
    },
    "condition": {"title": "Condition", "namespace": "Samplesheet", "scale": False, "placement": 910},
    "timepoint": {"title": "Timepoint", "namespace": "Samplesheet", "scale": False, "placement": 920},
    "reads_m": {
        "title": "Reads", "namespace": "Alignment", "suffix": " M", "format": "{:,.1f}", "scale": "Blues",
        "placement": 930, "description": "Primary alignments in the BAM (samtools flagstat), millions",
    },
    "mapped_pct": {
        "title": "Mapped", "namespace": "Alignment", "suffix": "%", "min": 0, "max": 100, "format": "{:,.1f}",
        "scale": "RdYlGn", "placement": 940, "description": "Mapped primary alignments (samtools flagstat)",
        "cond_formatting_rules": {"warn": [{"lt": SETTINGS["min_mapped"]}]},
    },
    "paired_pct": {
        "title": "Properly paired", "namespace": "Alignment", "suffix": "%", "min": 0, "max": 100, "format": "{:,.1f}",
        "scale": "RdYlGn", "placement": 950, "description": "Properly paired reads (paired-end data only)",
    },
    "dup_pct": {
        "title": "Duplicates", "namespace": "Alignment", "suffix": "%", "min": 0, "max": 100, "format": "{:,.1f}",
        "scale": "OrRd", "placement": 960, "description": "Reads marked as duplicates (only if the BAM has duplicates marked)",
    },
    "peaks": {
        "title": "Peaks", "namespace": "Peaks", "format": "{:,.0f}", "scale": "Purples", "placement": 970,
        "description": "Peaks in the samplesheet peak file",
    },
    "frip_pct": {
        "title": "FRiP", "namespace": "Peaks", "suffix": "%", "min": 0, "format": "{:,.1f}", "scale": "RdYlGn",
        "placement": 980, "description": f"Fraction of reads in peaks; flagged below {SETTINGS['min_frip']:g}% (ENCODE guideline)",
        "cond_formatting_rules": {"fail": [{"lt": SETTINGS["min_frip"]}]},
    },
    "jsd": {
        "title": "Enrichment", "namespace": "Peaks", "min": 0, "max": 1, "format": "{:,.2f}", "scale": "Greens",
        "placement": 990, "description": "deepTools plotFingerprint synthetic JS distance: 0 = like uniform background, higher = more enriched",
    },
    "n_se": {
        "title": "SEs", "namespace": "Super-enhancers", "format": "{:,.0f}", "scale": "Oranges", "placement": 1000,
        "description": "Super-enhancers called by ROSE2",
    },
    "n_te": {
        "title": "TEs", "namespace": "Super-enhancers", "format": "{:,.0f}", "scale": "Oranges", "placement": 1010,
        "hidden": True, "description": "Typical enhancers (stitched regions below the SE cut-off)",
    },
    "se_region_pct": {
        "title": "SE share of regions", "namespace": "Super-enhancers", "suffix": "%", "format": "{:,.1f}",
        "scale": "Oranges", "placement": 1020, "hidden": True, "description": "SEs as % of all stitched regions",
    },
    "se_signal_pct": {
        "title": "Signal in SEs", "namespace": "Super-enhancers", "suffix": "%", "min": 0, "max": 100, "format": "{:,.1f}",
        "scale": "Oranges", "placement": 1030, "description": "Share of all stitched-region signal that falls in SEs",
    },
    "se_median_kb": {
        "title": "Median SE length", "namespace": "Super-enhancers", "suffix": " kb", "format": "{:,.1f}",
        "scale": "Oranges", "placement": 1040, "hidden": True, "description": "Median length of the SEs",
    },
    "se_cutoff": {
        "title": "SE cut-off", "namespace": "Super-enhancers", "format": "{:,.0f}", "scale": False, "placement": 1050,
        "hidden": True, "description": "ROSE2 signal cut-off for SEs",
    },
    "top_se_gene": {
        "title": "Top SE gene", "namespace": "Super-enhancers", "scale": False, "placement": 1060,
        "description": "Gene of the strongest SE: its closest gene, or else its first proximal or overlapping gene (see Super-enhancers > Top SE genes)",
    },
    "crc_density": {
        "title": "CRC density", "namespace": "CRC", "suffix": "%", "min": 0, "max": 100, "format": "{:,.1f}", "scale": "Reds",
        "placement": 1070, "description": f"CRC network density; flagged above {SETTINGS['max_crc_density']:g}%",
        "cond_formatting_rules": {"warn": [{"gt": SETTINGS["max_crc_density"]}]},
    },
}

used = {key for st in STATS.values() for key in st}
general = {s: st for s, st in STATS.items() if st}
if general:
    write_mqc("enhancerflow_general_stats", {
        "id": "enhancerflow_general_stats",
        "plot_type": "generalstats",
        "headers": {key: header for key, header in HEADERS.items() if key in used},
        "data": general,
    })

with open("versions.yml", "w") as out:
    print('"' + PROCESS + '":', file=out)
    print("    python: " + platform.python_version(), file=out)
