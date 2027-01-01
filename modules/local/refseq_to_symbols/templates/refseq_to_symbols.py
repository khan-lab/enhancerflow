#!/usr/bin/env python3
"""Make ROSE2's REGION_TO_GENE table usable by crc: replace RefSeq IDs with gene symbols.

crc reads the OVERLAP_GENES, PROXIMAL_GENES and CLOSEST_GENE columns and matches TFs by
gene symbol, but ROSE2 writes RefSeq IDs. Symbols come from the RefSeq GTF (if given;
transcript version stripped), then from ROSE2's own GENE_TO_REGION table (same run, same
annotation), which takes priority. IDs are matched without their version suffix. IDs found in
neither, or listed without a gene name, are kept as they are and counted in the log.

Rendered as a Nextflow template, so no dollar signs or backslashes are used below
(tabs and newlines come from chr()).
"""
import gzip
import platform

TAB = chr(9)
NL = chr(10)

region_to_gene = "${region_to_gene}"
gene_to_region = "${gene_to_region}"
gtf = "${gtf ?: ''}"
out_path = "${task.ext.prefix ?: meta.id}_SE_REGION_TO_GENE_symbols.txt"


def open_text(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


def attribute(attributes, key):
    parts = attributes.split(key + ' "')
    return parts[1].split('"')[0] if len(parts) > 1 else ""


def strip_version(refseq_id):
    head, dot, version = refseq_id.rpartition(".")
    return head if dot and version.isdigit() else refseq_id


nm_to_symbol = {}
if gtf:
    with open_text(gtf) as fh:
        for line in fh:
            fields = line.rstrip(NL).split(TAB)
            if len(fields) < 9 or fields[2] != "transcript":
                continue
            transcript = strip_version(attribute(fields[8], "transcript_id"))
            symbol = attribute(fields[8], "gene_name")
            if symbol and transcript.startswith(("NM_", "NR_")):
                nm_to_symbol[transcript] = symbol

with open(gene_to_region) as fh:
    for line in fh:
        fields = line.rstrip(NL).split(TAB)
        if line.startswith("#") or fields[0] == "GENE_NAME" or len(fields) < 2:
            continue
        if fields[0] and fields[1]:
            nm_to_symbol[strip_version(fields[1])] = fields[0]

unmapped = set()
with open(region_to_gene) as fh, open(out_path, "w") as out:
    gene_cols = []
    for line in fh:
        fields = line.rstrip(NL).split(TAB)
        if line.startswith("#"):
            continue
        if fields[0] == "REGION_ID":
            gene_cols = [fields.index(c) for c in ("OVERLAP_GENES", "PROXIMAL_GENES", "CLOSEST_GENE")]
        else:
            for i in gene_cols:
                symbols = []
                for nm in filter(None, fields[i].split(",")):
                    symbol = nm_to_symbol.get(strip_version(nm))
                    if not symbol:
                        unmapped.add(nm)
                        symbol = nm
                    if symbol not in symbols:
                        symbols.append(symbol)
                fields[i] = ",".join(symbols)
        out.write(TAB.join(fields) + NL)
print("symbols known for %d RefSeq IDs; unmapped IDs kept as is: %d %s" % (len(nm_to_symbol), len(unmapped), sorted(unmapped)))

with open("versions.yml", "w") as versions:
    versions.write('"${task.process}":' + NL)
    versions.write("    python: " + platform.python_version() + NL)
