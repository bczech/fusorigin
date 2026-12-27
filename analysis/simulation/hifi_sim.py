#!/usr/bin/env python3
# HiFi-like reads (99.9% accuracy, length ~ N(15000, 3000)) from every template at a fixed depth.
# Usage: hifi_sim.py templates.fa depth seed tag > reads.fq
import random
import sys

import pysam

fa, depth, seed, tag = sys.argv[1], float(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
rng = random.Random(seed)
COMP = str.maketrans("ACGT", "TGCA")
SUB, INS, DEL = 0.0005, 0.00025, 0.00025
out = sys.stdout
for rec in pysam.FastxFile(fa):
    seq, n = rec.sequence, len(rec.sequence)
    k = 0
    for _ in range(round(depth * n / 15000)):
        ln = min(n, max(2000, int(rng.gauss(15000, 3000))))
        s = rng.randrange(0, n - ln + 1)
        read = seq[s:s + ln]
        if rng.random() < 0.5:
            read = read.translate(COMP)[::-1]
        mu = ln * (SUB + INS + DEL)
        edits = sorted((rng.randrange(ln), rng.random()) for _ in range(max(0, round(rng.gauss(mu, mu ** 0.5)))))
        parts, last = [], 0
        for p, r in edits:
            if p < last:
                continue
            parts.append(read[last:p])
            if r < SUB / (SUB + INS + DEL):
                parts.append(rng.choice([b for b in "ACGT" if b != read[p]]))
                last = p + 1
            elif r < (SUB + INS) / (SUB + INS + DEL):
                parts.append(rng.choice("ACGT"))
                last = p
            else:
                last = p + 1
        parts.append(read[last:])
        read = "".join(parts)
        out.write(f"@{tag}_{rec.name}_{k}\n{read}\n+\n{'I' * len(read)}\n")
        k += 1
