# Fraction of fusorigin DNA junctions recovered by each caller, per junction type.
# Usage: baseline_summary.py dir_of_baseline_compare_tsvs
import csv
import collections
import glob
import sys
K = ("severus", "sniffles", "severus_som", "sniffles_som")
tab, both, noj = collections.Counter(), [], collections.Counter()
for f in sorted(glob.glob(f"{sys.argv[1]}/*.tsv")):
    for r in csv.DictReader(open(f), delimiter="\t"):
        ok = {k: r.get(k, "-") != "-" and not r.get(k, "-").startswith("far") for k in K}
        if r["class"] == "no_dna_junction":
            for k in K:
                noj[k] += ok[k]
            noj["n"] += 1
            continue
        for t in (r["fusorigin_type"], "all"):
            tab[(t, "n")] += 1
            for k in K:
                tab[(t, k)] += ok[k]
        if not (ok["severus"] or ok["sniffles"]):
            both.append((r["line"], r["genes"], r["fusorigin_type"], r["class"], r["fusorigin_reads"]))
for t in ("all", "direct", "deletion", "insertion", "chain"):
    n = tab[(t, "n")]
    print(t, n, *(f"{k} {tab[(t, k)]} ({100 * tab[(t, k)] / n:.0f}%)" for k in K) if n else "")
print("missed by Severus and Sniffles2:", len(both))
for x in both:
    print("  ", *x)
print("no-junction events with a caller SV joining the windows:", dict(noj))
