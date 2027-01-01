#!/usr/bin/env python3
"""Split a genome FASTA into one file per sequence (chroms/<name>.fa), 50 bases per line.

crc (linlabcode/CRC) finds bases by byte offset and assumes 50-base lines
(utils.fetch_seq), so the line width of the input FASTA cannot be trusted.
Fails on an empty FASTA, sequence before the first header, and repeated or unusable
sequence names (one would overwrite another, or the file would land outside chroms/).

Rendered as a Nextflow template, so no dollar signs or backslashes are used below
(newlines come from chr()).
"""
import gzip
import os
import platform
import sys

WIDTH = 50
NL = chr(10)


def open_text(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


os.makedirs("chroms", exist_ok=True)
out = None
buf = ""
count = 0
names = set()
with open_text("${fasta}") as fh:
    for number, line in enumerate(fh, 1):
        line = line.rstrip()
        if line.startswith(">"):
            if out:
                if buf:
                    out.write(buf + NL)
                out.close()
            words = line[1:].split()
            name = words[0] if words else ""
            if name in ("", ".", "..") or "/" in name:
                sys.exit("ERROR: unusable sequence name on line %d of the FASTA: %r" % (number, line))
            if name in names:
                sys.exit("ERROR: sequence name %r appears twice in the FASTA (line %d)" % (name, number))
            names.add(name)
            out = open(os.path.join("chroms", name + ".fa"), "w")
            out.write(">" + name + NL)
            buf = ""
            count += 1
            continue
        if line and out is None:
            sys.exit("ERROR: sequence before the first FASTA header (line %d)" % number)
        buf += line
        while len(buf) >= WIDTH:
            out.write(buf[:WIDTH] + NL)
            buf = buf[WIDTH:]
if out:
    if buf:
        out.write(buf + NL)
    out.close()
if count == 0:
    sys.exit("ERROR: no sequences found in the FASTA")
print("wrote %d sequences to chroms/" % count)

with open("versions.yml", "w") as versions:
    versions.write('"${task.process}":' + NL)
    versions.write("    python: " + platform.python_version() + NL)
