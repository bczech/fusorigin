# Per-line classes, junction types, origins and haplotype summary of fusorigin runs.
# Usage: summary.py fusorigin_results_dir
import csv
import collections
import glob
import sys

d = sys.argv[1]


def load(f):
    return list(csv.DictReader((x for x in open(f) if not x.startswith("#")), delimiter="\t"))


tot, jt, orig, flags = collections.Counter(), collections.Counter(), collections.Counter(), collections.Counter()
ntr = hap1 = hap2 = conc_y = conc_n = 0
for f in sorted(glob.glob(f"{d}/*.tsv")):
    if "cohort" in f:
        continue
    rows = load(f)
    ntr += len(rows)
    E = {}
    for r in rows:
        E.setdefault(r["event"], r)
    c = collections.Counter(r["class"] for r in E.values())
    tot += c
    for r in E.values():
        if r["dna_type"] != "none":
            jt[r["dna_type"]] += 1
            orig[r["origin"]] += 1
            a, b = r["dna_hap_A"] != "NA", r["dna_hap_B"] != "NA"
            hap1 += a or b
            hap2 += a and b
            for k in "AB":
                conc_y += r[f"hap_concordance_{k}"] == "yes"
                conc_n += r[f"hap_concordance_{k}"] == "no"
        for fl in (r["flags"] or "NA").split(","):
            if fl != "NA":
                flags[fl.split(":")[0]] += 1
    print(f.split("/")[-1][:-4], len(rows), len(E), dict(sorted(c.items())), sep="\t")
print("TOTAL transcripts", ntr, "events", sum(tot.values()), dict(sorted(tot.items())))
print("junction types", dict(jt))
print("origins", dict(orig))
print("flags (events)", dict(flags))
print(f"hap: >=1 partner {hap1}, both {hap2}, concordance yes {conc_y} no {conc_n}")
