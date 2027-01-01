#!/usr/bin/env python3
"""Give every peak a unique name before ROSE2, ROSE_TO_BEDS, FRIP_SCORE and CRC read the peak file.

ROSE2 identifies peaks by the name column (column 4): peaks that share a name, or have none
("." or no fourth column), are merged into one and the signal of the others is lost. If every
peak has a unique name, the file is passed through unchanged (decompressed if gzipped).
Otherwise every peak is renamed peak_<n>, n being its position among the data lines
(1 = first), with coordinates, order and the other columns kept; the old and new names are
written to <sample>.peak_names.tsv. Comment, track and browser lines are kept as they are.

Rendered as a Nextflow template, so no dollar signs or backslashes are used below
(tabs and newlines come from chr()).
"""
import gzip
import os
import platform
import shutil
import sys

TAB = chr(9)
NL = chr(10)
CR = chr(13)

peaks = "${peaks}"
sample = "${meta.id}"
name = os.path.basename(peaks)
out_path = os.path.join("unique", name[:-3] if name.endswith(".gz") else name)
mapping_path = sample + ".peak_names.tsv"


def open_peaks():
    return gzip.open(peaks, "rb") if name.endswith(".gz") else open(peaks, "rb")


def lines():
    """(line number, line without its line ending, is a data line) for every line of the file."""
    with open_peaks() as fh:
        for number, raw in enumerate(fh, 1):
            line = raw.decode().rstrip(NL).rstrip(CR)
            yield number, line, bool(line.strip()) and not line.startswith(("#", "track", "browser"))


names, n_peaks, rename = set(), 0, False
for number, line, is_data in lines():
    if not is_data:
        continue
    fields = line.split(TAB)
    if len(fields) < 3 or not (fields[1].isdigit() and fields[2].isdigit()):
        sys.exit(f"ERROR: line {number} of {name} is not a BED line (tab-separated chrom, start, end): {line[:80]!r}")
    n_peaks += 1
    peak = fields[3] if len(fields) > 3 else ""
    if peak in ("", ".") or peak in names:
        rename = True
    names.add(peak)
if n_peaks == 0:
    sys.exit(f"ERROR: no peaks in {name}")

os.makedirs("unique", exist_ok=True)
if not rename:
    with open_peaks() as fh, open(out_path, "wb") as out:
        shutil.copyfileobj(fh, out)
    print(f"{name}: {n_peaks} peaks with unique names; file unchanged")
else:
    n = 0
    with open(out_path, "w") as out, open(mapping_path, "w") as mapping:
        mapping.write(TAB.join(["line", "original_name", "new_name"]) + NL)
        for number, line, is_data in lines():
            if not is_data:
                out.write(line + NL)
                continue
            n += 1
            fields = line.split(TAB)
            old = fields[3] if len(fields) > 3 else ""
            if len(fields) > 3:
                fields[3] = f"peak_{n}"
            else:
                fields.append(f"peak_{n}")
            out.write(TAB.join(fields) + NL)
            mapping.write(TAB.join([str(number), old, f"peak_{n}"]) + NL)
    print(f"{name}: {n_peaks} peaks, names missing or repeated; all renamed peak_<n> (see {mapping_path})")

with open("versions.yml", "w") as versions:
    versions.write('"${task.process}":' + NL)
    versions.write("    python: " + platform.python_version() + NL)
