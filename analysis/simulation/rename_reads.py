#!/usr/bin/env python3
# Concatenate per-template PBSIM3 FASTQ files, naming each read after its template.
# Usage: rename_reads.py templates.fa pbsim_prefix tag > reads.fq
import glob
import gzip
import re
import sys

fa, prefix, tag = sys.argv[1:4]
names = [line[1:].split()[0] for line in open(fa) if line.startswith(">")]
files = {}
for f in glob.glob(prefix + "_*.fq*") + glob.glob(prefix + "_*.fastq*"):
    m = re.search(r"_(\d+)\.f(ast)?q(\.gz)?$", f)
    if m:
        files[int(m.group(1))] = f
out = sys.stdout
for i, name in enumerate(names, 1):
    if i not in files:
        continue
    op = gzip.open if files[i].endswith(".gz") else open
    with op(files[i], "rt") as fh:
        for k, line in enumerate(fh):
            if k % 4 == 0:
                out.write(f"@{tag}_{name}_{k // 4}\n")
            elif k % 4 == 2:
                out.write("+\n")
            else:
                out.write(line)
