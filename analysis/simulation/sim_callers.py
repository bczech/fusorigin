#!/usr/bin/env python3
# Simulated junctions found by genome SV callers: an SV with both breakends within 1 kb of the true breakpoints.
# Usage: sim_callers.py truth.tsv sniffles.vcf severus_all.vcf severus_somatic.vcf
import csv
import re
import sys
from collections import Counter

TOL = 1000


def svs(path):
    out = []
    for line in open(path):
        if line[0] == "#":
            continue
        f = line.rstrip("\n").split("\t")
        if f[6] not in ("PASS", "."):
            continue
        info = dict(x.split("=", 1) if "=" in x else (x, True) for x in f[7].split(";"))
        t = info.get("SVTYPE", "")
        if t == "BND":
            m = re.search(r"[\[\]]([^:\[\]]+):(\d+)[\[\]]", f[4])
            if m:
                out.append((f[0], int(f[1]), m.group(1), int(m.group(2))))
        elif t in ("DEL", "DUP", "INV"):
            out.append((f[0], int(f[1]), f[0], int(info.get("END", f[1]))))
    return out


def joins(calls, a, b):
    for c1, p1, c2, p2 in calls:
        for x in ((c1, p1, c2, p2), (c2, p2, c1, p1)):
            if x[0] == a[0] and abs(x[1] - a[1]) <= TOL and x[2] == b[0] and abs(x[3] - b[1]) <= TOL:
                return True
    return False


def near_segment(calls, a, seg):
    c, lo, hi = seg
    for c1, p1, c2, p2 in calls:
        for x in ((c1, p1, c2, p2), (c2, p2, c1, p1)):
            if x[0] == a[0] and abs(x[1] - a[1]) <= TOL and x[2] == c and lo - TOL <= x[3] <= hi + TOL:
                return True
    return False


truth = list(csv.DictReader(open(sys.argv[1]), delimiter="\t"))
sets = {"sniffles": svs(sys.argv[2]), "severus": svs(sys.argv[3]), "severus_somatic": svs(sys.argv[4])}
tab = Counter()
for t in truth:
    if t["origin"] == "none" or t["type"] == "wrong_orientation":
        continue
    a, b = (t["chr_A"], int(t["bp_A"])), (t["chr_B"], int(t["bp_B"]))
    for k, calls in sets.items():
        if t["type"] == "chain":
            c, r, _ = t["chain"].split(":")
            seg = (c, int(r.split("-")[0]), int(r.split("-")[1]))
            ok = near_segment(calls, a, seg) and near_segment(calls, b, seg)
        else:
            ok = joins(calls, a, b)
        tab[(k, t["type"], t["origin"])] += ok
        tab[(k, t["type"], "n_" + t["origin"])] += 1
types = ["translocation", "inversion", "deletion", "deletion_small", "duplication", "insertion", "chain"]
for k in sets:
    print(k, " ".join(f"{ty}={tab[(k, ty, 'somatic')] + tab[(k, ty, 'germline')]}/{tab[(k, ty, 'n_somatic')] + tab[(k, ty, 'n_germline')]}"
                      f"(som {tab[(k, ty, 'somatic')]}/{tab[(k, ty, 'n_somatic')]})" for ty in types))
